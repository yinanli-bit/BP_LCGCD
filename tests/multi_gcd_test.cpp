#include "bplcgcd/multi_gcd.hpp"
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
using namespace multi;
// Direct specification: score all 8 completions per tail by reading physical
// coordinates, then sort each stripe and reconstruct the two cross lists.
// Exact integer test weights include collisions, ties and absent equations.
static void exhaustive(const Codebook &c, const Input &in, Plan p)
{
    Output out;
    multi::search(c, in, p, out);
    Bits all[2][64];
    for (int a = 0; a < 2; a++) {
        auto &rel = in.rel[a];
        std::vector<std::pair<double, int>> ids;
        for (int i = 0; i < p.stored; i++) {
            double penalty = 0;
            for (int j : c.bank[a][i].free)
                penalty += std::max(0., 4. - rel[j]);
            ids.emplace_back(penalty, i);
        }
        std::sort(ids.begin(), ids.end());
        unsigned selected = 0;
        int idx = 0;
        double best = 0;
        for (int t = 0; t < 8; t++) {
            int id = ids[t].second;
            selected |= 1u << id;
            auto &f = c.bank[a][id];
            auto key = [&](int i, int j) { return std::pair{rel[i], i} < std::pair{rel[j], j}; };
            auto v = f.free, piv = f.pivot;
            std::sort(v.begin(), v.end(), key);
            v.resize(12);
            std::sort(piv.begin(), piv.end(), key);
            std::reverse(piv.begin(), piv.end());
            Bits used, heads;
            for (int j = 0; j < 12; j++) {
                auto g = f.generator[c.index[a][id][v[j]]];
                used |= g;
                if (j < 3)
                    heads |= g;
            }
            piv.erase(std::remove_if(piv.begin(), piv.end(), [&](int j) { return !used[j]; }), piv.end());
            if (piv.size() > size_t(p.delta))
                piv.resize(p.delta);
            int taken = 0;
            if (p.steer)
                for (int i = 0; i < int(piv.size()) && taken < 3; i++)
                    if (heads[piv[i]])
                        std::swap(piv[taken++], piv[i]);
            std::vector<std::pair<std::pair<double, int>, Bits>> bins[8];
            for (int i = 0; i < p.probes; i++) {
                Bits word;
                double minimum = 0, value = 0;
                for (int h = 0; h < 8; h++) {
                    Bits free = in.hard[a];
                    double head = 0, sum = 0;
                    for (int j = 0; j < 12; j++)
                        if ((c.tails[i] | h) >> j & 1) {
                            free.flip(v[j]);
                            sum += rel[v[j]];
                            if (j < 3)
                                head += rel[v[j]];
                        }
                    Bits w = f.encode(in.s[a], free);
                    for (int j = 0; j < int(piv.size()); j++)
                        if (w[piv[j]] != in.hard[a][piv[j]]) {
                            sum += rel[piv[j]];
                            if (j < 3)
                                head += rel[piv[j]];
                        }
                    if (!h || head < minimum) {
                        minimum = head;
                        word = w;
                        value = sum;
                    }
                }
                bins[i % p.groups].push_back({{value, i}, word});
            }
            for (int i = 0; i < p.groups; i++)
                std::sort(bins[i].begin(), bins[i].end(),
                          [](auto &l, auto &r) { return l.first < r.first; });
            for (int i = 0; i < 8; i++) {
                auto w = bins[i % p.groups][i / p.groups].second;
                all[a][8 * i + t] = w;
                double x = 0;
                for (int j = 0; j < c.base.n; j++)
                    if (w[j] != in.hard[a][j])
                        x += rel[j];
                if ((!i && !t) || x < best) {
                    idx = 8 * i + t;
                    best = x;
                }
            }
        }
        CHECK(selected == out.work.selected[a]);
        std::swap(all[a][0], all[a][idx]);
    }
    int best = 0;
    for (int i = 0; i < 128; i++) {
        auto &e = out.list.items[i];
        CHECK(e.word.x == all[0][i == 1 ? 1 : i % 2 ? 0 : i / 2]);
        CHECK(e.word.z == all[1][i == 1 ? 1 : i % 2 ? i / 2 : 0]);
        CHECK(e.weight == int((e.word.x | e.word.z).count()));
        if (e.weight < out.list.items[best].weight)
            best = i;
    }
    CHECK(best == out.list.best);
}
void test(std::string dir)
{
    BinaryMatrix hx{}, hz{};
    for (auto *h : {&hx, &hz}) {
        FILE *fp = std::fopen((dir + (h == &hx ? "/hx.txt" : "/hz.txt")).c_str(), "r");
        CHECK(fp && binary_matrix_load(fp, h) == GF2_OK);
        std::fclose(fp);
    }
    QuantumCode code{};
    CHECK(quantum_code_init(&code, &hx, &hz) == QUANTUM_OK);
    Bank b(code);
    int n = b.n;
    for (int id = 0; id < 7; id++) {
        Codebook c(b, Design(id));
        CHECK(std::set<unsigned>(c.tails.begin(), c.tails.end()).size() == 256);
        for (auto m : c.tails)
            CHECK((m & 7) == 0 && m < 4096);
        for (int a = 0; a < 2; a++)
            for (auto &f : c.bank[a]) {
                for (auto &g : f.generator)
                    for (auto &h : b.axes[a].H)
                        CHECK((h & g).count() % 2 == 0);
                for (int j = 0; j < n; j++) {
                    Bits s, u;
                    u[j] = true;
                    for (int i = 0; i < int(b.axes[a].H.size()); i++)
                        s[i] = b.axes[a].H[i][j];
                    CHECK(f.encode(s, u) == u);
                    auto v = c.bank[a][0].encode(s, {});
                    CHECK((v ^ f.encode({}, v)) == f.encode(s, {}));
                }
            }
    }
    QbpWorkspace bp{};
    BitVector s{};
    CHECK(qbp_workspace_init(&bp, &code) == QUANTUM_OK && bit_vector_init(&s, hx.rows) == GF2_OK);
    std::vector<double> prior(n, std::log(27.));
    QbpPrior input{size_t(n), prior.data(), prior.data(), prior.data()};
    QbpConfig cfg{};
    cfg.max_iterations = 8;
    cfg.nms_scale = .625;
    Codebook bal(b, Design::Balanced), comp(b, Design::Complement);
    Pauli actual[N] = {};
    int direct = 0, failed = 0;
    for (int frame = 0; frame < 48; frame++) {
        if (frame)
            CHECK(quantum_depolarizing_sample(.1, 7701, frame, n, actual) == QUANTUM_OK);
        CHECK(quantum_code_syndrome(&code, actual, n, &s) == QUANTUM_OK);
        QbpResult post{};
        CHECK(qbp_decode(&bp, &cfg, &input, &s, &post) == QUANTUM_OK);
        auto &book = frame % 2 ? bal : comp;
        Plan p{16, 8,   frame % 2 ? 128 : 64, 12, 128, Rule::Risk, Mode::Join, true, false, false, 8, 0,
               0,  true};
        Output o, g;
        online = true;
        auto res = multi::decode(book, bp, cfg, input, s, p, o);
        online = false;
        CHECK(res.iterations == int(post.iterations_used));
        if (post.syndrome_matched) {
            direct++;
            CHECK(!res.evaluated && !o.work.local && res.word.x == b.pack(post.hard_estimate).x &&
                  res.word.z == b.pack(post.hard_estimate).z);
            continue;
        }
        failed++;
        CHECK(res.iterations == 8 && res.evaluated == 128 && o.work.local == 16 * p.probes &&
              o.work.head_cmp == 512 && o.work.head == 128);
        CHECK(o.work.local_cmp == 16 * (p.probes - 8));
        Input in(b, post, s);
        p.gate = true;
        online = true;
        multi::search(book, in, p, g);
        online = false;
        CHECK(g.list.count + g.work.skipped == 128 && g.list.items[g.list.best].word.x == res.word.x &&
              g.list.items[g.list.best].word.z == res.word.z);
        for (int i = 0; i < 128; i++) {
            auto &e = o.list.items[i];
            for (int a = 0; a < 2; a++)
                for (int j = 0; j < int(b.axes[a].H.size()); j++)
                    CHECK(((b.axes[a].H[j] & (a ? e.word.z : e.word.x)).count() & 1) == in.s[a][j]);
        }
        if (failed <= 3) {
            for (int a = 0; a < 2; a++)
                for (int j = 0; j < n; j++)
                    in.rel[a][j] = failed == 1 ? 0 : (j * 13 + a * 7) % 17;
            p.gate = false;
            p.groups = failed == 1 ? 1 : failed == 2 ? 4 : 8;
            p.steer = failed != 1;
            exhaustive(book, in, p);
        }
        if (failed == 1) {
            for (auto member :
                 {&Plan::active, &Plan::stored, &Plan::limit, &Plan::groups, &Plan::probes, &Plan::delta}) {
                auto invalid = p;
                invalid.*member = 0;
                rejects([&] { multi::search(book, in, invalid, g); });
            }
            auto wrong = cfg;
            wrong.fixed_iterations = true;
            rejects([&] { multi::decode(book, bp, wrong, input, s, p, g); });
        }
    }
    CHECK(direct && failed >= 3);
    std::printf("n=%d width=%d banks=224 BP=%d+%d full=%d exhaustive=%d PASS\n", n, N, direct, failed,
                failed * 128, 3 * 128);
    qbp_workspace_free(&bp);
    bit_vector_free(&s);
    quantum_code_free(&code);
    binary_matrix_free(&hx);
    binary_matrix_free(&hz);
}
int main(int argc, char **argv)
{
    for (int i = 1; i < argc; i++)
        test(argv[i]);
#ifdef CSS_WRAP
    std::printf("online GE=%d wrapped allocations=%d BP=%d\n", ge, allocs, bpcalls);
    CHECK(!ge && !allocs && bpcalls == (argc - 1) * 48);
#endif
}
