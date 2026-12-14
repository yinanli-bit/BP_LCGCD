#include "bplcgcd/surface_gcd.hpp"
extern "C" {
#include "bplcgcd/tep.h"
}
#include <unordered_map>
#include <memory>
using namespace surface;
extern "C" {
#include "bplcgcd/quantum_exact_gcd.h"
#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_lcosd.h"
}
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
void require(bool ok, const char *message)
{
    if (!ok)
        throw std::runtime_error(message);
}

struct Experiment {
    QuantumCode code{};
    QuantumExactWorkspace exact{};
    QuantumDecoderWorkspace lc{};
    QuantumLcosdWorkspace *osd = nullptr;
    BitVector syndrome{};
    BinaryMatrix hx{}, hz{};
    ~Experiment()
    {
        quantum_lcosd_free(osd);
        quantum_decoder_free(&lc);
        quantum_exact_free(&exact);
        bit_vector_free(&syndrome);
        quantum_code_free(&code);
        binary_matrix_free(&hx);
        binary_matrix_free(&hz);
    }

    static void load(BinaryMatrix &h, const char *path)
    {
        FILE *f = std::fopen(path, "r");
        require(f, "matrix open");
        auto status = binary_matrix_load(f, &h);
        std::fclose(f);
        require(status == GF2_OK, "matrix load");
    }

    void init(char **paths, bool legacy)
    {
        load(hx, paths[0]);
        load(hz, paths[1]);
        require(quantum_code_init(&code, &hx, &hz) == QUANTUM_OK, "code");
        require(bit_vector_init(&syndrome, hx.rows) == GF2_OK, "syndrome allocation");
        require(quantum_exact_init(&exact, &code) == DECODE_SUCCESS, "exact init");
        // Reuse the original offline stabilizer membership checker also
        // when legacy postprocessing is disabled. Never used by Exact-GCD.
        QuantumLcgcdConfig config{};
        config.score_mode = PRIOR_WEIGHT;
        config.stop_policy = QUANTUM_STOP_DISABLED;
        config.delta = legacy ? 8 : 0;
        config.candidate_limit = 128;
        require(quantum_decoder_init(&lc, &code, &config) == DECODE_SUCCESS, "LC init");
        if (legacy) {
            auto cfg = quantum_lcosd_defaults;
            cfg.candidate_limit = 128;
            require(quantum_lcosd_init(&osd, &code, &cfg) == DECODE_SUCCESS, "LCOSD init");
        }
    }

    bool success(const Pauli *physical, const Pauli *recovery)
    {
        QuantumRecoveryCheck c{};
        require(quantum_recovery_check(&lc, physical, recovery, hx.cols, &c) == QUANTUM_OK &&
                    c.syndrome_matched,
                "invalid recovery");
        return c.logical_success;
    }
};

// Software oracle only, never called by the fixed schedule decoder.
List reference(const Graph &g, const Basis &b, const Soft &a, const Word &s, const Word &ref, int limit)
{
    std::array<double, K> weights{};
    std::array<uint8_t, K> mask{};
    for (int j = 0; j < b.k; ++j)
        weights[j] = a.rel[b.free[j]];
    TepGenerator heap{};
    BitVector pattern{size_t(b.k), mask.data()};
    require(tep_generator_init_exact(&heap, weights.data(), b.k) == TEP_OK, "heap");
    Word base = b.encode(s, ref);
    List list;
    for (int i = 0; i < limit; ++i) {
        double c;
        require(tep_generator_next(&heap, &pattern, &c) == TEP_OK, "prefix");
        Word w = base;
        int flips = 0, xors = 0;
        for (int j = 0; j < b.k; ++j)
            if (mask[j]) {
                w ^= b.generator[j];
                ++flips;
                xors += b.generator[j].count() - 1;
            }
        list.add(g, a, w, flips, xors, c);
    }
    tep_generator_free(&heap);
    return list;
}

struct Observe {
    const Graph &g;
    const Soft &a;
    const List &golden;
    const Word &s;
    int truth, frame, iterations, pw;
    std::array<double, 4> votes;
    std::unordered_map<Word, int> ranks{};
    void init()
    {
        for (int i = 0; i < golden.count; ++i)
            ranks.emplace(golden.items[i].word, i + 1);
    }
    void emit(const std::string &name, const List &l, int cap, Metric mode, int residual, int basis = 0,
              int used = 0) const
    {
        auto z = choose(l, used ? used : cap, mode, votes);
        auto &w = l.items[z.best];
        require(g.syndrome(w.word) == s, "winner syndrome");
        int target = choose(golden, cap, Metric::Posterior, votes).best;
        int first = 0, keep = 0, overlap = 0, flips = 0, xors = 0, inversions = 0, minpw = N + 1, seen = 0;
        for (int j = 0; j < z.used; ++j) {
            const auto &e = l.items[j];
            auto it = ranks.find(e.word);
            if (it != ranks.end()) {
                keep |= it->second == target + 1;
                overlap += it->second <= cap;
            }
            if (e.label == truth) {
                if (!first)
                    first = j + 1;
                minpw = std::min(minpw, e.cost.pw);
            }
            seen |= 1 << e.label;
            flips += e.flips;
            xors += e.xors;
            inversions += j && e.partial < l.items[j - 1].partial;
        }
        std::printf("%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n", frame, name.c_str(),
                    cap, iterations, w.label != truth, z.used, z.best + 1, first, keep, overlap, flips,
                    xors, inversions, residual, basis, pw, w.cost.pw, first ? minpw : -1,
                    int(std::bitset<4>(seen).count()), w.flips);
    }
};

void plain(int frame, const char *name, int it, int wrong, int used, int pw, int residual)
{
    std::printf("%d,%s,%d,%d,%d,%d,-1,-1,-1,-1,-1,-1,-1,%d,-1,%d,-1,-1,-1,-1\n", frame, name, used, it,
                wrong, used, residual, pw);
}

void optimize(Observe &o, const Basis &natural, const Basis &center, const std::string &stage)
{
    auto &g = o.g;
    auto &a = o.a;
    auto &s = o.s;
    auto compare = [&](const std::string &key, const List &list, int residual) {
        for (auto [suffix, metric] : std::vector<std::pair<std::string, Metric>>{{"pw", Metric::Weight},
                                                                                 {"swt", Metric::Posterior},
                                                                                 {"mix", Metric::Mix},
                                                                                 {"vote", Metric::Vote},
                                                                                 {"mass", Metric::Mass}})
            o.emit(key + "_" + suffix, list, 128, metric, residual);
    };
    int live = (s ^ g.syndrome(a.hard)).count();
    compare("exact", o.golden, live);
    auto plain = reference(g, center, a, s, a.hard, 128);
    compare("center", plain, live);
    for (int radius : {1, 2, 3, 4, 5, 0}) {
        Projection p(g, a, s, radius ? radius : 4, 3, radius != 0);
        auto base = natural.encode(s, p.ref);
        List l = o.golden;
        for (int j = 0; j < 128; ++j) {
            auto &e = l.items[j];
            e.word ^= base ^ o.golden.items[0].word;
            e.cost = score(g, a, e.word);
            e.label = g.label(e.word);
        }
        if (radius == 4) {
            compare("r4", l, p.after);
            compare("centerR4", reference(g, center, a, s, p.ref, 128), p.after);
        } else
            o.emit(radius ? "r" + std::to_string(radius) : "unit4", l, 128, Metric::Posterior, p.after);
    }
    if (stage == "pilot")
        return;
    auto anchored = [&](const List &input) {
        // Complete the prefix with the two canonical logical generators.
        List q;
        const auto &x = input.items[0].word;
        q.add(g, a, x, 0, 0, 0);
        Anchors pair(g, center);
        int id[2] = {pair.x, pair.z};
        for (int k = 1; k < 4; ++k) {
            auto w = x;
            double cost = 0;
            for (int b = 0; b < 2; ++b)
                if (k & (1 << b)) {
                    w ^= center.generator[id[b]];
                    cost += a.rel[center.free[id[b]]];
                }
            int flips = k == 3 ? 2 : 1;
            q.add(g, a, w, flips, flips * (g.d - 1), cost);
        }
        for (int i = 1; i < input.count && q.count < 128; ++i) {
            auto &e = input.items[i];
            if (e.word != q.items[1].word && e.word != q.items[2].word && e.word != q.items[3].word)
                q.items[q.count++] = e;
        }
        return q;
    };
    List q = anchored(plain);
    o.emit("anchor_swt", q, 128, Metric::Posterior, live);
    o.emit("anchor_vote", q, 128, Metric::Vote, live);
    o.emit("sector", q, 128, Metric::Sector, live);
    require(o.votes == strips(g, a, s, 0), "strip parity");
    auto combined = o.votes;
    auto initial = o.votes;
    Soft uniform = a;
    uniform.rel.fill(1);
    o.votes = strips(g, uniform, s, 0);
    if (stage != "screen")
        o.emit("majority", q, 128, Metric::Sector, live);
    o.votes = initial;
    for (int block : {1, 2, 3, 4}) {
        o.votes = strips(g, a, s, block);
        if (block >= 2)
            for (int i = 0; i < 4; ++i)
                combined[i] += o.votes[i];
        auto name = std::to_string(block);
        o.emit("strip" + name, q, 128, Metric::Sector, live);
        o.emit("soft" + name, q, 128, Metric::Vote, live);
        o.emit("partial" + name, plain, 128, Metric::Sector, live);
    }
    if (stage == "screen")
        return;
    o.votes = combined;
    o.emit("ensemble", q, 128, Metric::Sector, live);
    o.emit("blend", q, 128, Metric::Vote, live);
}

void hardware(Observe &o, const Basis &natural, const Basis &center, const std::string &stage)
{
    // Construct once outside the per-frame search. All tables are independent of BP.
    static const Schedule orb(Order::Orb, 16, 4, 256), shift(Order::Shift, 16, 4, 128),
        chase(Order::Chase, 16, 2, 128), small(Order::Chase, 8, 2, 37), medium(Order::Orb, 12, 3, 128),
        narrow(Order::Orb, 8, 3, 64), heavy(Order::Orb, 16, 2, 128), four(Order::Four, 0, 0, 4),
        forced(Order::Four, 16, 4, 128);
    Search h;
    Anchors cn(o.g, center), nn(o.g, natural);
    int live = (o.s ^ o.g.syndrome(o.a.hard)).count();
    auto search = [&](const Basis &b, const Schedule &table, Metric mode, int bits = 0,
                      bool early = false) {
        h.run(o.g, b, &b == &center ? cn : nn, o.a, o.s, table, mode, bits, early);
    };
    auto emit = [&](std::string key, const List &list, int n, Metric m = Metric::Posterior, int used = 0) {
        o.emit(key, list, n, m, live, 0, used);
    };
    o.votes = evidence(o.g, o.a, o.s);
    if (stage == "tune") {
        for (auto [name, table] :
             std::vector<std::pair<std::string, const Schedule *>>{{"orb", &orb},
                                                                   {"shift", &shift},
                                                                   {"chase", &chase},
                                                                   {"q12", &medium},
                                                                   {"q8", &narrow},
                                                                   {"h2", &heavy},
                                                                   {"chase8", &small}}) {
            search(center, *table, Metric::Posterior);
            for (int l : {16, 32, 64, 128})
                if (l <= table->count)
                    emit(name, h.list, l);
            if (table->count == 37)
                emit(name, h.list, 37);
        }
        for (int bits : {0, 4, 6, 8}) {
            search(center, orb, Metric::Posterior, bits);
            emit("quant" + std::to_string(bits), h.list, 128);
            search(center, four, Metric::Sector, bits);
            o.votes = evidence(o.g, o.a, o.s, bits);
            emit("cuts" + std::to_string(bits), h.list, 4, Metric::Sector);
        }
        return;
    }
    for (int l : {16, 64, 128, 256}) {
        emit("exact_swt", o.golden, l);
        emit("exact_pw", o.golden, l, Metric::Weight);
    }
    search(natural, orb, Metric::Posterior);
    emit("edge_orb", h.list, 128);
    search(center, orb, Metric::Posterior);
    for (int l : {16, 64, 128, 256})
        emit("orb", h.list, l);
    emit("orb_pw", h.list, 128, Metric::Weight);
    emit("orb_sector", h.list, 128, Metric::Sector);
    search(center, shift, Metric::Posterior);
    emit("shift", h.list, 128);
    search(center, chase, Metric::Posterior);
    emit("chase", h.list, 128);
    for (int bits : {0, 4, 6, 8}) {
        o.votes = evidence(o.g, o.a, o.s, bits);
        search(center, four, Metric::Sector, bits);
        emit("four" + std::to_string(bits), h.list, 4, Metric::Sector);
        if (!bits) {
            emit("four_swt", h.list, 4);
            emit("four_pw", h.list, 4, Metric::Weight);
        }
    }
    o.votes = evidence(o.g, o.a, o.s, 6);
    search(center, forced, Metric::Sector, 6);
    emit("cover6", h.list, 128, Metric::Sector);
    emit("cover6_swt", h.list, 128);
    int full = h.list.items[h.decision.best].label;
    search(center, forced, Metric::Sector, 6, true);
    require(full == h.list.items[h.decision.best].label, "early logical mismatch");
    emit("early6", h.list, 128, Metric::Sector, h.decision.used);
    o.votes = evidence(o.g, o.a, o.s, 0);
    search(center, forced, Metric::Sector);
    emit("cover", h.list, 128, Metric::Sector);
    emit("cover_swt", h.list, 128);
}
void multi(Observe &o, const Bank &bank)
{
    static const Schedule orb(Order::Orb, 16, 4, 128), four(Order::Four, 0, 0, 4);
    o.votes = evidence(o.g, o.a, o.s, 6);
    int live = (o.s ^ o.g.syndrome(o.a.hard)).count();
    o.emit("exact_swt", o.golden, 128, Metric::Posterior, live);
    Search h;
    for (bool weak : {false, true})
        for (int m : {1, 4, 8, 16}) {
            if (m == 1 && weak)
                continue;
            int id = bank.select(o.g, o.a, m, weak);
            auto key = std::string(weak ? "min" : "sum") + std::to_string(m);
            auto evaluate = [&](const Schedule &schedule, Metric mode, const std::string &name) {
                h.run(o.g, bank.bases[id], bank.anchors[id], o.a, o.s, schedule, mode, 6);
                o.emit(key + name, h.list, schedule.count, mode, live, id);
            };
            evaluate(orb, Metric::Posterior, "_orb");
            o.emit(key + "_vote", h.list, 128, Metric::Sector, live, id);
            evaluate(four, Metric::Sector, "_four");
        }
}
void run(Experiment &e, double p, int begin, int frames, int seed, const std::string &stage)
{
    Graph g(e.code, (stage == "A" || stage == "pilot" || stage == "screen") ? Radius : 0);
    Basis natural(g, e.code), center(g, e.code, g.d / 2);
    std::unique_ptr<Bank> bank;
    if (stage == "C")
        bank = std::make_unique<Bank>(g, e.code);
    for (int j = 0; j < natural.k; ++j)
        require(int(e.exact.form.sys_to_orig[g.r + j]) == natural.free[j], "golden order");
    PauliProbabilities probs{};
    double llr[3];
    require(quantum_depolarizing_probabilities(p, &probs) == QUANTUM_OK &&
                quantum_prior_llr(&probs, llr) == QUANTUM_OK,
            "channel");
    std::vector<double> prior(g.n, llr[0]);
    QbpPrior input{size_t(g.n), prior.data(), prior.data(), prior.data()};
    QbpConfig bp{};
    bp.max_iterations = 8;
    bp.nms_scale = .625;
    bp.fixed_iterations = false;
    std::vector<Pauli> physical(g.n), trace(g.n * L);
    int failed = 0, checked = 0;
    std::puts("frame,method,L,it,wrong,used,best,first,keep,overlap,flips,xors,inversions,residual,basis,"
              "true_pw,win_pw,correct_min_pw,classes,win_flips");
    for (int f = begin; f < begin + frames; ++f) {
        require(quantum_depolarizing_sample(p, seed, f, g.n, physical.data()) == QUANTUM_OK &&
                    quantum_code_syndrome(&e.code, physical.data(), g.n, &e.syndrome) == QUANTUM_OK,
                "sample");
        QbpResult post{};
        auto b = qbp_decode(&e.exact.bp, &bp, &input, &e.syndrome, &post);
        require(b == QUANTUM_OK && post.iterations_used <= bp.max_iterations &&
                    (post.syndrome_matched || post.iterations_used == bp.max_iterations),
                "bounded BP");
        int pw = std::count_if(physical.begin(), physical.end(), [](Pauli x) { return x != PAULI_I; });
        int it = post.iterations_used;
        plain(f, "QNMS", it, !post.syndrome_matched || !e.success(physical.data(), post.hard_estimate), 0,
              pw, !post.syndrome_matched);
        if (post.syndrome_matched)
            continue;
        ++failed;
        Word s;
        for (int i = 0; i < g.r; ++i)
            s[i] = e.syndrome.data[i];
        Soft a(g, post);
        int cap = (stage == "B" || stage == "validation") ? 256 : 128;
        auto golden = reference(g, natural, a, s, a.hard, cap);
        int truth = g.label(g.pack(physical.data()));
        Observe o{g, a, golden, s, truth, f, it, pw, vote(g, a, s, a.hard)};
        o.init();
        if (failed <= 12) {
            QuantumExactConfig cfg{size_t(cap), POSTERIOR_SWT, QUANTUM_STOP_DISABLED};
            QuantumExactTrace sink{size_t(cap), trace.data(), nullptr};
            QuantumExactResult out{};
            require(quantum_exact_search(&e.exact, &cfg, &post, &e.syndrome, &sink, &out) ==
                        DECODE_TRUNCATED,
                    "golden check");
            for (int j = 0; j < cap; ++j) {
                auto &y = golden.items[j];
                require(y.word == g.pack(trace.data() + j * g.n) &&
                            (y.label == truth) == e.success(physical.data(), trace.data() + j * g.n),
                        "golden prefix or coset");
            }
            auto z = choose(golden, cap, Metric::Posterior, o.votes);
            require(out.best_index == size_t(z.best + 1) && out.cost == golden.items[z.best].cost.swt,
                    "golden score");
            checked += cap;
        }
        if (stage == "A" || stage == "pilot" || stage == "screen")
            optimize(o, natural, center, stage);
        else if (stage == "tune" || stage == "B" || stage == "validation")
            hardware(o, natural, center, stage);
        else if (stage == "C")
            multi(o, *bank);
        else
            throw std::invalid_argument("stage");
        if (e.osd)
            for (int mode : {0, 1}) {
                QuantumDecodeResult r{};
                auto status = mode ? quantum_bp_lcosd_decode(e.osd, &post, &e.syndrome, &r)
                                   : quantum_lcgcd_decode(&e.lc, &post, &e.syndrome, &r);
                require((status == DECODE_SUCCESS || status == DECODE_TRUNCATED) && r.candidate_valid &&
                            r.stop_reason == DECODE_STOP_BUDGET && r.stats.candidates_evaluated == 128,
                        "legacy budget");
                plain(f, mode ? "LCOSD" : "LCGCD", it, !e.success(physical.data(), r.recovery), 128, pw,
                      -1);
            }
    }
    std::fprintf(stderr, "d=%d bp=%d failed=%d checked_prefix=%d status=PASS\n", g.d, frames, failed,
                 checked);
}
} // namespace
int main(int argc, char **argv)
{
    try {
        require(argc == 9,
                "usage: surface_sim hx hz p start count seed {pilot|screen|A|tune|B|validation|C} legacy");
        Experiment e;
        e.init(argv + 1, std::stoi(argv[8]) != 0);
        int start = std::stoi(argv[4]), count = std::stoi(argv[5]);
        require(start >= 0 && count > 0 && start <= 100000000 - count, "frame range");
        const std::string stage = argv[7];
        require(stage == "pilot" || stage == "screen" || stage == "A" || stage == "tune" || stage == "B" ||
                    stage == "validation" || stage == "C",
                "stage");
        run(e, std::stod(argv[3]), start, count, std::stoi(argv[6]), argv[7]);
        return std::ferror(stdout) ? 2 : 0;
    } catch (const std::exception &x) {
        std::fprintf(stderr, "ERROR %s\n", x.what());
        return 1;
    }
}
