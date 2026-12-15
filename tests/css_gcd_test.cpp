#include "bplcgcd/css_gcd.hpp"
extern "C" {
#include "bplcgcd/quantum_channel.h"
}
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
using namespace css;
#define CHECK(x)                                                                                           \
    do {                                                                                                   \
        if (!(x)) {                                                                                        \
            std::fprintf(stderr, "failed %s:%d: %s\n", __FILE__, __LINE__, #x);                            \
            std::exit(1);                                                                                  \
        }                                                                                                  \
    } while (0)

#ifdef CSS_WRAP
static int ge, allocs, bpcalls;
static bool online;
extern "C" {
Gf2Status __real_binary_matrix_systematize(const BinaryMatrix *, BinarySystematic *);
Gf2Status __wrap_binary_matrix_systematize(const BinaryMatrix *h, BinarySystematic *f)
{
    ge += online;
    return __real_binary_matrix_systematize(h, f);
}
QuantumStatus __real_qbp_decode(QbpWorkspace *, const QbpConfig *, const QbpPrior *, const BitVector *,
                                QbpResult *);
QuantumStatus __wrap_qbp_decode(QbpWorkspace *w, const QbpConfig *c, const QbpPrior *p, const BitVector *s,
                                QbpResult *r)
{
    bpcalls += online;
    return __real_qbp_decode(w, c, p, s, r);
}
void *__real_malloc(size_t);
void *__wrap_malloc(size_t n)
{
    allocs += online;
    return __real_malloc(n);
}
void *__real_calloc(size_t, size_t);
void *__wrap_calloc(size_t n, size_t z)
{
    allocs += online;
    return __real_calloc(n, z);
}
void *__real_realloc(void *, size_t);
void *__wrap_realloc(void *p, size_t n)
{
    allocs += online;
    return __real_realloc(p, n);
}
void *__real__Znwm(size_t);
void *__wrap__Znwm(size_t n)
{
    allocs += online;
    return __real__Znwm(n);
}
}
#else
static bool online;
#endif

template <class F> void rejects(F f)
{
    try {
        f();
    } catch (const std::invalid_argument &) {
        return;
    }
    CHECK(false);
}
// Recompute the local shortlist by fully encoding *all* trial masks. The
// actual decoder instead uses projections to delta bits before expansion.
static void reference(const Bank &b, const Input &in, const Config &c, const List &l)
{
    using Key = std::pair<double, int>;
    std::array<std::vector<Bits>, 2> sides;
    for (int a = 0; a < 2; a++) {
        auto &rel = in.rel[a];
        auto &side = sides[a];
        side.resize(c.limit / 2);
        std::vector<Key> keys;
        for (int i = 0; i < c.stored; i++) {
            double value = 0;
            for (auto j : b.axes[a].bank[i].free)
                value += std::max(0., 4. - rel[j]);
            keys.emplace_back(value, i);
        }
        std::sort(keys.begin(), keys.end());
        double anchor = 1e99;
        int id = -1;
        for (int t = 0; t < c.active; t++) {
            auto &f = b.axes[a].bank[keys[t].second];
            auto piv = f.pivot, free = f.free;
            std::sort(piv.begin(), piv.end(),
                      [&](int i, int j) { return Key{-rel[i], i} < Key{-rel[j], j}; });
            std::stable_sort(free.begin(), free.end(), [&](int i, int j) { return rel[i] < rel[j]; });
            std::vector<Key> ranks;
            std::vector<Bits> words;
            for (int h = 0; h < c.probes; h++) {
                auto v = in.hard[a];
                for (int i = 0; i < 12; i++)
                    if (b.patterns[h] >> i & 1)
                        v.flip(free[i]);
                auto y = f.encode(in.s[a], v);
                words.push_back(y);
                auto diff = y ^ in.hard[a];
                double cost = 0;
                for (int j : free)
                    if (diff[j])
                        cost += rel[j];
                for (int j = 0; j < c.delta; j++)
                    if (diff[piv[j]])
                        cost += rel[piv[j]];
                ranks.emplace_back(cost, h);
            }
            std::sort(ranks.begin(), ranks.end());
            for (int j = 0; j < c.limit / 2 / c.active; ++j) {
                int idx = j * c.active + t;
                side[idx] = words[ranks[j].second];
                double sum = 0;
                for (int i = 0; i < b.n; i++)
                    if (side[idx][i] != in.hard[a][i])
                        sum += rel[i];
                if (sum < anchor) {
                    anchor = sum;
                    id = idx;
                }
            }
        }
        std::swap(side[id], side[0]);
    }
    for (int j = 0; j < c.limit; j++) {
        int x = j == 1 ? 1 : (j % 2 == 0 ? j / 2 : 0);
        int z = j == 1 ? 1 : (j % 2 == 1 ? j / 2 : 0);
        CHECK(l.items[j].word.x == sides[0][x] && l.items[j].word.z == sides[1][z]);
    }
}

static void instance(std::string dir)
{
    BinaryMatrix hx{}, hz{};
    for (auto *h : {&hx, &hz}) {
        auto fp = std::fopen((dir + (h == &hx ? "/hx.txt" : "/hz.txt")).c_str(), "r");
        CHECK(fp && binary_matrix_load(fp, h) == GF2_OK);
        std::fclose(fp);
    }
    QuantumCode code{};
    CHECK(quantum_code_init(&code, &hx, &hz) == QUANTUM_OK);
    {
        Bank b(code);
        int n = b.n;
        QbpWorkspace bp{};
        CHECK(qbp_workspace_init(&bp, &code) == QUANTUM_OK);
        BitVector s{}, syn{};
        CHECK(bit_vector_init(&s, hx.rows) == GF2_OK && bit_vector_init(&syn, hx.rows) == GF2_OK);
        std::vector<double> prior(n, std::log(27.));
        QbpPrior input{size_t(n), prior.data(), prior.data(), prior.data()};
        QbpConfig cfg{};
        cfg.max_iterations = 8;
        cfg.nms_scale = .625;
        Config c{128, 16, 8, 12, 256, Order::Soft, Score::Posterior, true};
        std::array<Pauli, N> truth{}, w{};
        List l;
        int direct = 0, failed = 0, checks = 0;
        for (auto &a : b.axes)
            for (auto &f : a.bank) {
                for (size_t i = 0; i < f.generator.size(); i++) {
                    auto &v = f.generator[i];
                    for (auto &h : a.H)
                        CHECK((v & h).count() % 2 == 0);
                    for (size_t j = 0; j < f.free.size(); j++)
                        CHECK(v[f.free[j]] == (i == j));
                }
                // Covers redundant checks too. Decode syndrome of every unit error.
                for (int j = 0; j < n; j++) {
                    Bits y, unit;
                    unit[j] = true;
                    for (size_t i = 0; i < a.H.size(); i++)
                        y[i] = a.H[i][j];
                    CHECK(f.encode(y, unit) == unit);
                }
            }
        for (int frame = 0; frame < 128; frame++) {
            CHECK(quantum_depolarizing_sample(.10, 8404, frame, n, truth.data()) == QUANTUM_OK);
            if (!frame)
                truth.fill(PAULI_I);
            CHECK(quantum_code_syndrome(&code, truth.data(), n, &s) == QUANTUM_OK);
            QbpResult post{};
            CHECK(qbp_decode(&bp, &cfg, &input, &s, &post) == QUANTUM_OK);
            online = true;
            auto result = decode(b, bp, cfg, input, s, c, l);
            online = false;
            CHECK(result.iterations == int(post.iterations_used));
            if (post.syndrome_matched) {
                direct++;
                CHECK(result.evaluated == 0 && l.count == 0);
                b.unpack(result.word, w.data());
                CHECK(std::equal(w.begin(), w.begin() + n, post.hard_estimate));
                continue;
            }
            ++failed;
            CHECK(result.iterations == 8 && result.evaluated == 128 && l.stats.probes == 4096 &&
                  l.stats.discarded == 3968);
            Input in(b, post, s);
            if (failed <= 10) {
                auto prev = rank_input(b, post, s, bp, input, 1);
                QbpWorkspace oracle{};
                CHECK(qbp_workspace_init(&oracle, &code) == QUANTUM_OK);
                auto cfg7 = cfg;
                cfg7.max_iterations = 7;
                QbpResult p7{};
                CHECK(qbp_decode(&oracle, &cfg7, &input, &s, &p7) == QUANTUM_OK && !p7.syndrome_matched);
                Input exact(b, p7, s);
                for (int a = 0; a < 2; a++)
                    for (int i = 0; i < n; i++) {
                        CHECK(std::abs(prev.rel[a][i] - exact.rel[a][i]) < 1e-10);
                        CHECK(prev.hard[a][i] == exact.hard[a][i] || exact.rel[a][i] < 1e-10);
                    }
                qbp_workspace_free(&oracle);
                auto hist = c;
                hist.history = .5;
                online = true;
                auto sample = decode(b, bp, cfg, input, s, hist, l);
                online = false;
                CHECK(sample.evaluated == 128);
                b.unpack(sample.word, w.data());
                CHECK(quantum_code_syndrome(&code, w.data(), n, &syn) == QUANTUM_OK &&
                      std::equal(syn.data, syn.data + syn.length, s.data));
                search(b, in, c, l);
            }
            if (failed <= 5)
                reference(b, in, c, l);
            for (int i = 0; i < 4; i++) {
                Config cc = c;
                if (i == 1) {
                    cc.condition = true;
                    cc.active = 4;
                    cc.score = Score::Prior;
                }
                if (i == 2) {
                    cc.delta = 0;
                    cc.order = Order::Orb;
                    cc.limit = 64;
                }
                if (i == 3) {
                    cc.order = Order::Hard;
                    cc.touched = true;
                    cc.score = Score::Mixed;
                    cc.limit = 256;
                }
                online = true;
                search(b, in, cc, l);
                online = false;
                CHECK(l.count == cc.limit);
                int best = 0;
                for (int j = 0; j < l.count; j++) {
                    auto &e = l.items[j];
                    b.unpack(e.word, w.data());
                    CHECK(quantum_code_syndrome(&code, w.data(), n, &syn) == QUANTUM_OK);
                    CHECK(std::equal(syn.data, syn.data + syn.length, s.data));
                    CHECK(quantum_candidate_cost(w.data(), in.weights.data(), n, POSTERIOR_SWT) == e.swt);
                    CHECK(quantum_candidate_cost(w.data(), in.weights.data(), n, PRIOR_WEIGHT) == e.weight);
                    if (cost(e, cc.score) < cost(l.items[best], cc.score))
                        best = j;
                    ++checks;
                }
                CHECK(best == l.best);
                if (!i) {
                    CHECK(l.items[best].word.x == result.word.x && l.items[best].word.z == result.word.z);
                    auto gate = cc;
                    gate.bound_blocks = 8;
                    List gated;
                    rejects([&]() { search(b, in, gate, gated); });
                    gate.score = Score::Prior;
                    for (int blocks : {1, 4, 8}) {
                        gate.bound_blocks = blocks;
                        online = true;
                        search(b, in, gate, gated);
                        online = false;
                        auto &want = l.items[winner(l, 128, Score::Prior)].word;
                        auto &got = gated.items[gated.best].word;
                        CHECK(want.x == got.x && want.z == got.z && gated.count >= 16 &&
                              gated.count <= 128);
                    }
                    cc.stop = 4;
                    List short_list;
                    search(b, in, cc, short_list);
                    CHECK(short_list.count % 16 == 0 && short_list.count <= 128 &&
                          short_list.best == winner(l, short_list.count, cc.score));
                    for (int j = 0; j < short_list.count; j++)
                        CHECK(l.items[j].word.x == short_list.items[j].word.x &&
                              l.items[j].word.z == short_list.items[j].word.z);
                }
            }
            if (failed == 1) {
                auto invalid = c;
                invalid.limit = 127;
                rejects([&]() { search(b, in, invalid, l); });
                invalid = c;
                invalid.active = 0;
                rejects([&]() { search(b, in, invalid, l); });
                if (n == 144) {
                    s.data[0] ^= 1;
                    rejects([&]() { Input bad(b, post, s); });
                    s.data[0] ^= 1;
                }
                Input tied = in;
                for (auto &rel : tied.rel)
                    rel.fill(0);
                search(b, tied, c, l);
                reference(b, tied, c, l);
            }
        }
        cfg.fixed_iterations = true;
        rejects([&]() { decode(b, bp, cfg, input, s, c, l); });
        CHECK(direct && failed);
        std::printf("n=%d direct=%d failed=%d full_words_checked=%d PASS\n", n, direct, failed, checks);
        bit_vector_free(&s);
        bit_vector_free(&syn);
        qbp_workspace_free(&bp);
    }
    quantum_code_free(&code);
    binary_matrix_free(&hx);
    binary_matrix_free(&hz);
}
int main(int argc, char **argv)
{
    CHECK(argc == 8);
    for (int i = 1; i < argc; i++)
        instance(argv[i]);
#ifdef CSS_WRAP
    std::printf("bounded calls=%d GE=%d wrapped allocations=%d\n", bpcalls, ge, allocs);
    CHECK(bpcalls == 7 * 138 && !ge && !allocs);
#endif
}
