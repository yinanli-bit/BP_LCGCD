#include "bplcgcd/surface_gcd.hpp"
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
using namespace surface;
#define CHECK(x)                                                                                           \
    do {                                                                                                   \
        if (!(x)) {                                                                                        \
            std::fprintf(stderr, "failed %s:%d: %s\n", __FILE__, __LINE__, #x);                            \
            std::exit(1);                                                                                  \
        }                                                                                                  \
    } while (0)

#ifdef SURFACE_WRAP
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
static void order_test()
{
    for (Order kind : {Order::Chase, Order::Orb, Order::Shift}) {
        Schedule t(kind, 8, 3, 93);
        std::vector<std::tuple<int, int, unsigned>> ref;
        for (unsigned mask = 0; mask < 256; ++mask) {
            int weight = 0, key = 0;
            for (int j = 0; j < 8; ++j)
                if (mask & (1u << j)) {
                    ++weight;
                    key += j + 1;
                }
            if (weight <= 3)
                ref.emplace_back(kind == Order::Chase ? weight : 0,
                                 key + (kind == Order::Shift ? 2 * weight : 0), mask);
        }
        std::sort(ref.begin(), ref.end());
        CHECK(ref.size() == size_t(t.count));
        for (int j = 0; j < t.count; ++j)
            CHECK(t.rom[j].mask == std::get<2>(ref[j]));
    }
    CHECK(quantize(9, 4) == 15 && quantize(.25, 4) == 1 && quantize(.1, 4) == 0);
    rejects([]() { Schedule t(Order::Chase, 8, 2, 38); });
    rejects([]() { Schedule t(Order::Four, 0, 0, 3); });
    rejects([]() { Schedule t(Order::Orb, 24, 5, 32); });
    rejects([]() { quantize(1, 5); });
}
static void exercise(const std::string &path)
{
    BinaryMatrix hx{}, hz{};
    for (auto h : {&hx, &hz}) {
        auto f = std::fopen((path + (h == &hx ? "/hx.txt" : "/hz.txt")).c_str(), "r");
        CHECK(f && binary_matrix_load(f, h) == GF2_OK);
        std::fclose(f);
    }
    QuantumCode code{};
    CHECK(quantum_code_init(&code, &hx, &hz) == QUANTUM_OK);
    {
        Graph g(code);
        Basis b(g, code, g.d / 2);
        Anchors anchors(g, b);
        std::unique_ptr<Bank> bank;
        if (g.d >= 5)
            bank = std::make_unique<Bank>(g, code);
        Schedule four(Order::Four, 0, 0, 4), table(Order::Four, 8, 3, 64), orb(Order::Orb, 8, 3, 64);
        Search h;
        QbpWorkspace bp{};
        CHECK(qbp_workspace_init(&bp, &code) == QUANTUM_OK);
        std::array<double, N> llr{};
        llr.fill(std::log(27.));
        QbpPrior prior{size_t(g.n), llr.data(), llr.data(), llr.data()};
        QbpConfig cfg{};
        cfg.max_iterations = 8;
        cfg.nms_scale = .625;
        BitVector measured{};
        CHECK(bit_vector_init(&measured, g.r) == GF2_OK);
        std::array<Pauli, N> error{};
        std::mt19937 rng(987);
        int passed = 0, failed = 0, checked = 0, detours = 0;
        int frames = g.d == 3 ? 4096 : 320;
        for (int f = 0; f < frames; ++f) {
            CHECK(quantum_depolarizing_sample(.10, 1111, f, g.n, error.data()) == QUANTUM_OK);
            if (!f)
                error.fill(PAULI_I);
            CHECK(quantum_code_syndrome(&code, error.data(), g.n, &measured) == QUANTUM_OK);
            if (g.d == 3)
                for (int i = 0; i < g.r; ++i)
                    measured.data[i] = (f >> i) & 1;
            Word s;
            for (int i = 0; i < g.r; ++i)
                s[i] = measured.data[i];
            QbpResult post{};
            CHECK(qbp_decode(&bp, &cfg, &prior, &measured, &post) == QUANTUM_OK);
            if (!post.syndrome_matched) {
                ++failed;
                Soft a(g, post);
                if (bank && failed <= 12) {
                    for (bool weak : {false, true})
                        for (int m : {1, 4, 8, 16}) {
                            online = true;
                            int id = bank->select(g, a, m, weak);
                            CHECK(id >= 0 && id < m);
                            h.run(g, bank->bases[id], bank->anchors[id], a, s, four, Metric::Sector, 6);
                            online = false;
                            CHECK(g.syndrome(h.list.items[h.decision.best].word) == s);
                            auto &base = bank->bases[id];
                            for (int c = 0; c < 2; ++c)
                                for (int j = 0; j < g.d; ++j) {
                                    int cut = bank->cuts[id][c];
                                    int col = c ? g.n + cut * g.d + j : j * g.d + cut;
                                    CHECK(std::find(base.free.begin(), base.free.begin() + base.k, col) !=
                                          base.free.begin() + base.k);
                                }
                        }
                }
                CHECK(vote(g, a, s, a.hard) == strips(g, a, s, 0));
                Projection p(g, a, s, 4);
                CHECK(p.after == int((g.syndrome(p.ref) ^ s).count()) && p.after <= p.before);
                for (auto sched : {&table, &four, &orb}) {
                    Metric mode = sched == &orb ? Metric::Posterior : Metric::Sector;
                    online = true;
                    h.run(g, b, anchors, a, s, *sched, mode, 6);
                    online = false;
                    auto &list = h.list;
                    CHECK(list.count == sched->count && list.items[0].flips == 0);
                    Word base = b.encode(s, a.hard);
                    CHECK(list.items[0].word == base);
                    std::set<std::string> seen;
                    int classes = 0;
                    std::vector<int> ids(b.k);
                    std::iota(ids.begin(), ids.end(), 0);
                    std::stable_sort(ids.begin(), ids.end(), [&](int i, int j) {
                        return quantize(a.rel[b.free[i]], 6) < quantize(a.rel[b.free[j]], 6);
                    });
                    for (int i = 0; i < list.count; ++i) {
                        auto &y = list.items[i];
                        CHECK(seen.insert(y.word.to_string()).second);
                        CHECK(g.syndrome(y.word) == s);
                        classes |= 1 << y.label;
                        if (sched == &orb) {
                            Word ref = a.hard;
                            for (int j = 0; j < 8; ++j)
                                if (sched->rom[i].mask & (1u << j))
                                    ref.flip(b.free[ids[j]]);
                            CHECK(y.word == b.encode(s, ref));
                        }
                        g.unpack(y.word, error.data());
                        CHECK(quantum_candidate_cost(error.data(), a.swt.data(), g.n, POSTERIOR_SWT) ==
                              y.cost.swt);
                        CHECK(quantum_candidate_cost(error.data(), a.swt.data(), g.n, PRIOR_WEIGHT) ==
                              y.cost.pw);
                        ++checked;
                    }
                    if (mode == Metric::Sector) {
                        CHECK(classes == 15);
                        int label = list.items[h.decision.best].label;
                        h.run(g, b, anchors, a, s, *sched, mode, 6, true);
                        CHECK(label == h.list.items[h.decision.best].label);
                    }
                }
                // For any valid word, every local detour must vote for its exact
                // sector, even when reliabilities force different paths.
                for (int j = 0; j < 2 * g.n; ++j)
                    a.rel[j] = 1 + (rng() % 50) / 10.;
                a.hard = b.encode(s, a.hard);
                for (int block = 0; block <= std::min(4, g.d); ++block) {
                    auto loss = strips(g, a, s, block);
                    CHECK(loss[g.label(a.hard)] == 0 && std::count(loss.begin(), loss.end(), 0.) == 1);
                    ++detours;
                }
                a.rel.fill(0);
                h.run(g, b, anchors, a, s, table, Metric::Sector, 6, true);
                CHECK(h.decision.used == 64);
                if (failed == 1)
                    rejects([&] { h.run(g, b, anchors, a, s, orb, Metric::Posterior, 0, true); });
            } else
                ++passed;
            online = true;
            auto result =
                decode(bp, cfg, prior, measured, g, b, anchors, four, Metric::Sector, 6, false, h);
            online = false;
            CHECK(g.syndrome(result.word) == s);
            CHECK(result.iterations == int(post.iterations_used));
            CHECK(result.candidates == (post.syndrome_matched ? 0 : 4));
            if (post.syndrome_matched)
                CHECK(g.pack(post.hard_estimate) == result.word);
            else
                CHECK(result.iterations == 8);
        }
        cfg.fixed_iterations = true;
        rejects(
            [&] { decode(bp, cfg, prior, measured, g, b, anchors, four, Metric::Sector, 6, false, h); });
        CHECK(failed > 0 && passed > 0);
        std::printf("d=%d frames=%d direct=%d failed=%d candidates=%d strip_checks=%d PASS\n", g.d, frames,
                    passed, failed, checked, detours);
        bit_vector_free(&measured);
        qbp_workspace_free(&bp);
    }
    quantum_code_free(&code);
    binary_matrix_free(&hx);
    binary_matrix_free(&hz);
}
int main(int argc, char **argv)
{
    CHECK(argc == 7);
    order_test();
    for (int i = 1; i < argc; ++i)
        exercise(argv[i]);
#ifdef SURFACE_WRAP
    std::printf("online GE=%d wrapped allocations=%d BP calls=%d\n", ge, allocs, bpcalls);
    CHECK(!ge && !allocs && bpcalls == 4096 + 320 * 5);
#endif
}
