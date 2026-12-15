#include "bplcgcd/css_gcd.hpp"
#include "bplcgcd/surface_gcd.hpp"
extern "C" {
#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_exact_gcd.h"
#include "bplcgcd/quantum_lcosd.h"
#include "bplcgcd/tep.h"
}
#include <algorithm>
#include <cstdio>
#include <cmath>
#include <memory>
#include <numeric>
#include <string>
#include <stdexcept>

using namespace css;
namespace
{
void require(bool ok, const char *reason)
{
    if (!ok)
        throw std::runtime_error(reason);
}
struct Setup {
    BinaryMatrix hx{}, hz{};
    QuantumCode code{};
    BitVector s{};
    QuantumExactWorkspace exact{};
    QuantumDecoderWorkspace lc{};
    QuantumLcosdWorkspace *osd = nullptr;
    ~Setup()
    {
        quantum_lcosd_free(osd);
        quantum_decoder_free(&lc);
        quantum_exact_free(&exact);
        bit_vector_free(&s);
        quantum_code_free(&code);
        binary_matrix_free(&hx);
        binary_matrix_free(&hz);
    }
    void init(char **paths, bool legacy)
    {
        for (auto m : {&hx, &hz}) {
            FILE *fp = std::fopen(*paths++, "r");
            require(fp, "open");
            auto st = binary_matrix_load(fp, m);
            std::fclose(fp);
            require(st == GF2_OK, "matrix");
        }
        require(quantum_code_init(&code, &hx, &hz) == QUANTUM_OK && bit_vector_init(&s, hx.rows) == GF2_OK,
                "input");
        require(quantum_exact_init(&exact, &code) == DECODE_SUCCESS, "exact init");
        QuantumLcgcdConfig cfg{};
        cfg.delta = 8;
        cfg.candidate_limit = 128;
        cfg.stop_policy = QUANTUM_STOP_DISABLED;
        cfg.score_mode = PRIOR_WEIGHT;
        require(quantum_decoder_init(&lc, &code, &cfg) == DECODE_SUCCESS, "LC init");
        if (legacy) {
            auto o = quantum_lcosd_defaults;
            o.candidate_limit = 128;
            require(quantum_lcosd_init(&osd, &code, &o) == DECODE_SUCCESS, "OSD init");
        }
    }
    bool good(const Pauli *err, const Pauli *rec)
    {
        QuantumRecoveryCheck v{};
        require(quantum_recovery_check(&lc, err, rec, hx.cols, &v) == QUANTUM_OK && v.syndrome_matched,
                "invalid recovery");
        return v.logical_success;
    }
};

// A k-bit syndrome-independent projection per axis, used only after scoring.
// Span of the opposite kernel modulo the measured stabilizer checks.
struct Diagnostics {
    const Bank &b;
    std::vector<Bits> masks[2];
    explicit Diagnostics(const Bank &bank) : b(bank)
    {
        for (int a = 0; a < 2; a++) {
            std::array<Bits, N> rows{};
            auto extend = [&](Bits w) {
                for (int j = 0; j < b.n; j++)
                    if (w[j]) {
                        if (rows[j].none()) {
                            rows[j] = w;
                            return true;
                        }
                        w ^= rows[j];
                    }
                return false;
            };
            for (auto &h : b.axes[a].H)
                extend(h);
            for (auto &g : b.axes[1 - a].bank[0].generator)
                if (extend(g))
                    masks[a].push_back(g);
            require(masks[a].size() ==
                        b.n - b.axes[0].bank[0].pivot.size() - b.axes[1].bank[0].pivot.size(),
                    "logical dimension");
        }
    }
    bool correct(const Pair &w, const Pair &err) const
    {
        auto dx = w.x ^ err.x, dz = w.z ^ err.z;
        for (auto &h : masks[0])
            if ((dx & h).count() % 2)
                return false;
        for (auto &h : masks[1])
            if ((dz & h).count() % 2)
                return false;
        return true;
    }
};

struct Report {
    const Diagnostics &diag;
    const Pair err;
    int frame;
    // Collision-safe duplicate accounting, outside the decoder.
    void emit(const char *name, const List &l, int limit, Score score, int forced = -1) const
    {
        int best = forced >= 0 ? forced : winner(l, l.count, score);
        int first = 0, dup = 0, minpw = 999;
        std::array<int, 512> slot{};
        for (int j = 0; j < l.count; ++j) {
            auto &e = l.items[j];
            if (diag.correct(e.word, err)) {
                if (!first)
                    first = j + 1;
                minpw = std::min(minpw, e.weight);
            }
            unsigned key = (std::hash<Bits>()(e.word.x) + 37 * std::hash<Bits>()(e.word.z)) & 511;
            while (slot[key]) {
                auto &w = l.items[slot[key] - 1].word;
                if (w.x == e.word.x && w.z == e.word.z) {
                    dup++;
                    break;
                }
                key = (key + 1) & 511;
            }
            slot[key] = j + 1;
        }
        auto &s = l.stats;
        auto &w = l.items[best];
        std::printf("%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%u,%u,0,0,%d\n", frame, name, limit,
                    !diag.correct(w.word, err), l.count, best + 1, first, dup, w.weight, first ? minpw : -1,
                    s.probes, s.local_ones, s.discarded, s.flips, s.xors, s.base_reads, s.comparisons,
                    s.selected[0], s.selected[1], s.last_batch);
    }
};

// The original Exact heap and column order, with packed XOR for the experiment.
// Verify against quantum_exact_search including the entire ordered prefix.
void reference(const Bank &b, const Input &in, Setup &e, const QbpResult &post, const Report &o,
               bool verify, bool orb)
{
    auto &f = e.exact.form;
    int k = 2 * b.n - f.rank;
    std::vector<double> weights(k);
    std::vector<uint8_t> flip(k);
    std::vector<Pair> gen(k);
    Pair base{};
    auto put = [&](Pair &v, int col) { (col < b.n ? v.x : v.z)[col % b.n] = true; };
    for (int i = 0; i < int(f.rank); i++) {
        int bit = 0;
        for (size_t j = 0; j < e.s.length; j++)
            bit ^= f.row_transform.data[i * e.s.length + j] & e.s.data[j];
        if (bit)
            put(base, f.sys_to_orig[i]);
    }
    for (int j = 0; j < k; j++) {
        int col = f.sys_to_orig[f.rank + j];
        weights[j] = in.rel[col / b.n][col % b.n];
        put(gen[j], col);
        for (int i = 0; i < int(f.rank); i++)
            if (e.exact.columns[j * f.rank + i])
                put(gen[j], f.sys_to_orig[i]);
        if (in.hard[col / b.n][col % b.n]) {
            base.x ^= gen[j].x;
            base.z ^= gen[j].z;
        }
    }
    List l;
    auto add = [&]() {
        auto v = base;
        for (int j = 0; j < k; j++)
            if (flip[j]) {
                v.x ^= gen[j].x;
                v.z ^= gen[j].z;
                l.stats.flips++;
                l.stats.xors += int(gen[j].x.count() + gen[j].z.count()) - 1;
            }
        l.push(v, in, b.n, Score::Posterior);
    };
    TepGenerator heap{};
    BitVector mask{size_t(k), flip.data()};
    require(tep_generator_init_exact(&heap, weights.data(), k) == TEP_OK, "heap init");
    for (int i = 0; i < 128; i++) {
        double cost;
        require(tep_generator_next(&heap, &mask, &cost) == TEP_OK, "exact next");
        add();
    }
    l.stats.probes = heap.partial_patterns_generated;
    tep_generator_free(&heap);
    if (verify) {
        std::vector<Pauli> truth(b.n), trace(b.n * 128);
        b.unpack(o.err, truth.data());
        QuantumExactTrace t{128, trace.data(), nullptr};
        QuantumExactResult r{};
        QuantumExactConfig cfg{128, POSTERIOR_SWT, QUANTUM_STOP_DISABLED};
        require(quantum_exact_search(&e.exact, &cfg, &post, &e.s, &t, &r) == DECODE_TRUNCATED &&
                    r.best_index == size_t(l.best + 1) && r.cost == l.items[l.best].swt,
                "Exact winner");
        for (int i = 0; i < 128; i++) {
            auto p = trace.data() + i * b.n;
            auto w = b.pack(p);
            require(w.x == l.items[i].word.x && w.z == l.items[i].word.z &&
                        e.good(truth.data(), p) == o.diag.correct(w, o.err),
                    "Exact prefix or logical label");
        }
    }
    o.emit("Exact", l, 128, Score::Posterior);
    o.emit("ExactPW", l, 128, Score::Prior);
    if (orb) {
        std::vector<int> idx(k);
        std::iota(idx.begin(), idx.end(), 0);
        std::stable_sort(idx.begin(), idx.end(), [&](int i, int j) { return weights[i] < weights[j]; });
        l.stats = {};
        l.count = 0;
        for (int i = 0; i < 128; i++) {
            std::fill(flip.begin(), flip.end(), 0);
            for (int j = 0; j < 12; j++)
                if (b.patterns[i] >> j & 1)
                    flip[idx[j]] = 1;
            add();
        }
        l.stats.probes = 128;
        o.emit("JointORB", l, 128, Score::Posterior);
    }
}

struct Trial {
    std::string name;
    Config cfg;
    bool score;
};
std::vector<Trial> design(const std::string &phase)
{
    std::vector<Trial> v;
    auto add = [&](std::string name, int m, int active, int d, int probes, Order kind, bool select,
                   bool scores = false, int limit = 128, double stop = -1) {
        v.push_back({name, {limit, m, active, d, probes, kind, Score::Posterior, select, stop}, scores});
    };
    using O = Order;
    if (phase == "pilot") {
        add("Split", 1, 1, 0, 128, O::Orb, false);
        add("Chase", 1, 1, 0, 128, O::Chase, false);
        add("Sort", 1, 1, 0, 256, O::Soft, false);
        add("Local", 1, 1, 8, 256, O::Soft, false);
        add("Pick", 16, 1, 0, 128, O::Orb, true);
        add("Spread", 8, 8, 0, 128, O::Orb, false);
        add("Pick4", 16, 4, 0, 128, O::Orb, true);
        add("PickLC", 16, 4, 8, 128, O::Soft, true, true);
        add("SpreadLC", 8, 8, 8, 128, O::Soft, false, true);
        add("Wide", 16, 16, 12, 256, O::Soft, false, true);
    } else if (phase == "screen") {
        add("Base4", 4, 4, 0, 128, O::Orb, false);
        add("Pick4", 16, 4, 0, 128, O::Orb, true);
        add("Pick8", 16, 8, 0, 128, O::Orb, true);
        add("Soft0", 16, 4, 0, 128, O::Soft, true);
        add("Soft4", 16, 4, 4, 128, O::Soft, true);
        add("Soft8", 16, 4, 8, 128, O::Soft, true, true);
        add("Hard8", 16, 4, 8, 128, O::Hard, true);
        add("Touch8", 16, 4, 8, 128, O::Soft, true);
        v.back().cfg.touched = true;
        add("Soft12", 16, 4, 12, 128, O::Soft, true);
        add("Soft16", 16, 4, 16, 128, O::Soft, true);
        add("Short", 16, 4, 8, 64, O::Soft, true);
        add("Long", 16, 4, 8, 256, O::Soft, true);
        add("Wide8", 16, 8, 8, 128, O::Soft, true, true);
        add("Wide12", 16, 8, 12, 256, O::Soft, true, true);
        add("Bias", 16, 8, 12, 256, O::Soft, true, true);
        v.back().cfg.anchor_bias = 3;
        add("Broad", 16, 16, 12, 128, O::Soft, false, true);
    } else if (phase == "tune") {
        add("Lean", 16, 4, 0, 128, O::Orb, true, true);
        add("LeanY", 16, 2, 0, 128, O::Orb, true, true);
        v.back().cfg.condition = true;
        add("Core", 16, 8, 12, 256, O::Soft, true, true);
        add("Cube", 16, 8, 12, 256, O::Soft, true, true);
        v.back().cfg.cube = true;
        add("Y", 16, 4, 12, 256, O::Soft, true, true);
        v.back().cfg.condition = true;
        add("Y8", 16, 8, 12, 256, O::Soft, true, true);
        v.back().cfg.condition = true;
        add("Small", 16, 4, 12, 256, O::Soft, true, true);
        add("Heavy", 16, 16, 12, 256, O::Soft, false, true);
    } else if (phase == "gate") {
        for (int blocks : {0, 1, 4, 8}) {
            add(blocks ? "Gate" + std::to_string(blocks) : "CorePW", 16, 8, 12, 256, O::Soft, true);
            v.back().cfg.score = Score::Prior;
            v.back().cfg.bound_blocks = blocks;
        }
    } else if (phase == "history") {
        add("Core", 16, 8, 12, 256, O::Soft, true, true);
        for (int i : {1, 2, 3, 4}) {
            add("Hist" + std::to_string(i), 16, 8, 12, 256, O::Soft, true, true);
            v.back().cfg.history = i * .25;
        }
        add("Lean", 16, 4, 0, 128, O::Orb, true, true);
        add("HistLean", 16, 4, 0, 128, O::Orb, true, true);
        v.back().cfg.history = .5;
        add("HistCond", 16, 8, 12, 256, O::Soft, true, true);
        v.back().cfg.history = .5;
        v.back().cfg.condition = true;
    } else if (phase == "ablation") {
        add("Split", 1, 1, 0, 128, O::Orb, false, true);
        add("OneLC", 1, 1, 12, 256, O::Soft, false);
        add("Fixed4", 4, 4, 0, 128, O::Orb, false);
        add("Fixed8", 8, 8, 0, 128, O::Orb, false);
        add("Pick1", 16, 1, 0, 128, O::Orb, true);
        add("Pick4", 16, 4, 0, 128, O::Orb, true, true);
        add("Pick8", 16, 8, 0, 128, O::Orb, true);
        add("PickAll", 16, 16, 0, 128, O::Orb, false);
        for (int d : {0, 4, 8, 12}) {
            add("D" + std::to_string(d), 16, 8, d, 256, O::Soft, true, true);
        }
        add("FixedLC", 8, 8, 12, 256, O::Soft, false);
        add("Pick4LC", 16, 4, 12, 256, O::Soft, true);
        add("Short8", 16, 8, 12, 128, O::Soft, true);
        add("Short16", 16, 16, 12, 128, O::Soft, false);
        add("Diag", 16, 8, 12, 256, O::Soft, true, true);
        v.back().cfg.diagonal = true;
        add("Hard", 16, 8, 12, 256, O::Hard, true, true);
        add("LeanLocal", 16, 4, 8, 64, O::Soft, true, true);
    } else if (phase == "main" || phase == "holdout") {
        add("Split", 1, 1, 0, 128, O::Orb, false);
        add("Lean", 16, 4, 0, 128, O::Orb, true, true);
        add("Core", 16, 8, 12, 256, O::Soft, true, true);
        add("Cond", 16, 8, 12, 256, O::Soft, true, true);
        v.back().cfg.condition = true;
        if (phase == "main")
            for (int cap : {16, 32, 64, 256})
                add("L" + std::to_string(cap), 16, 8, 12, 256, O::Soft, true, true, cap);
        for (int threshold : {2, 6}) {
            add("Stop" + std::to_string(threshold), 16, 8, 12, 256, O::Soft, true, false, 128, threshold);
            v.back().cfg.score = Score::Prior;
        }
    } else
        throw std::invalid_argument("phase");
    return v;
}
struct Special {
    surface::Graph graph;
    surface::Basis center;
    surface::Anchors anchors;
    surface::Schedule schedule{surface::Order::Four, 0, 0, 4};
    explicit Special(const QuantumCode &c)
        : graph(c, 0), center(graph, c, graph.d / 2), anchors(graph, center)
    {
    }
    void run(const Bank &b, const Input &in, const QbpResult &post, const BitVector &syndrome,
             const Report &o)
    {
        surface::Soft a(graph, post);
        surface::Search work;
        surface::Word s;
        for (size_t i = 0; i < syndrome.length; i++)
            s[i] = syndrome.data[i];
        work.run(graph, center, anchors, a, s, schedule, surface::Metric::Sector, 6, false);
        List l;
        Pauli buf[N];
        for (int j = 0; j < 4; j++) {
            graph.unpack(work.list.items[j].word, buf);
            l.push(b.pack(buf), in, b.n, Score::Posterior);
        }
        o.emit("P2", l, 4, Score::Posterior, work.decision.best);
    }
};

void run(Setup &e, double p, int start, int frames, int seed, const std::string &phase, bool planar)
{
    Bank b(e.code);
    Diagnostics diag(b);
    auto plans = design(phase);
    std::unique_ptr<Special> spec;
    if (planar)
        spec = std::make_unique<Special>(e.code);
    PauliProbabilities prob{};
    double prior[3];
    require(quantum_depolarizing_probabilities(p, &prob) == QUANTUM_OK &&
                quantum_prior_llr(&prob, prior) == QUANTUM_OK,
            "channel");
    std::vector<double> llr(b.n, prior[0]);
    QbpPrior input{size_t(b.n), llr.data(), llr.data(), llr.data()};
    QbpConfig cfg{};
    cfg.max_iterations = 8;
    cfg.nms_scale = .625;
    cfg.fixed_iterations = false;
    std::vector<Pauli> physical(b.n), check(b.n);
    int failed = 0;
    std::puts("frame,method,L,wrong,used,best,first,dup,weight,minpw,probes,violations,dropped,flips,xors,"
              "reads,compares,maskX,maskZ,states,pool,it");
    for (int f = start; f < start + frames; ++f) {
        require(quantum_depolarizing_sample(p, seed, f, b.n, physical.data()) == QUANTUM_OK &&
                    quantum_code_syndrome(&e.code, physical.data(), b.n, &e.s) == QUANTUM_OK,
                "frame");
        QbpResult post{};
        require(qbp_decode(&e.exact.bp, &cfg, &input, &e.s, &post) == QUANTUM_OK &&
                    post.iterations_used <= 8 && (post.syndrome_matched || post.iterations_used == 8),
                "bounded BP");
        bool bad = !post.syndrome_matched || !e.good(physical.data(), post.hard_estimate);
        std::printf("%d,QNMS,0,%d,0,0,%d,0,0,0,0,0,0,0,0,0,0,0,0,0,0,%d\n", f, bad, !post.syndrome_matched,
                    int(post.iterations_used));
        if (post.syndrome_matched)
            continue;
        failed++;
        Input in(b, post, e.s);
        Report out{diag, b.pack(physical.data()), f};
        reference(b, in, e, post, out, failed <= 3, true);
        if (spec)
            spec->run(b, in, post, e.s, out);
        Pair complete;
        for (auto &t : plans) {
            List l;
            if (t.cfg.history)
                search(b, rank_input(b, post, e.s, e.exact.bp, input, t.cfg.history), t.cfg, l);
            else
                search(b, in, t.cfg, l);
            require(l.count == t.cfg.limit || t.cfg.stop >= 0 || t.cfg.bound_blocks, "budget");
            if (phase == "gate") {
                auto &w = l.items[l.best].word;
                if (t.cfg.bound_blocks)
                    require(w.x == complete.x && w.z == complete.z, "PW pruning differs");
                else
                    complete = w;
            }
            int win = l.best;
            b.unpack(l.items[win].word, check.data());
            require(e.good(physical.data(), check.data()) == diag.correct(l.items[win].word, out.err),
                    "winner verification");
            out.emit(t.name.c_str(), l, t.cfg.limit, t.cfg.score);
            if (t.score) {
                out.emit((t.name + "PW").c_str(), l, t.cfg.limit, Score::Prior);
                out.emit((t.name + "Mix").c_str(), l, t.cfg.limit, Score::Mixed);
                if (phase != "pilot")
                    out.emit((t.name + "Tie").c_str(), l, t.cfg.limit, Score::Tie);
            }
        }
        if (e.osd)
            for (int i = 0; i < 2; i++) {
                QuantumDecodeResult r{};
                auto status = i ? quantum_bp_lcosd_decode(e.osd, &post, &e.s, &r)
                                : quantum_lcgcd_decode(&e.lc, &post, &e.s, &r);
                require(status == DECODE_TRUNCATED && r.candidate_valid &&
                            r.stop_reason == DECODE_STOP_BUDGET && r.stats.candidates_evaluated == 128,
                        "LC budget");
                std::printf("%d,%s,128,%d,128,-1,-1,-1,-1,-1,%d,0,0,0,0,0,0,0,0,%d,%d,0\n", f,
                            i ? "LCOSD" : "LCGCD", !e.good(physical.data(), r.recovery),
                            int(r.stats.partial_patterns_generated), int(r.stats.trellis_states_visited),
                            int(r.work.path_pool_peak));
            }
    }
    std::fprintf(stderr, "n=%d frames=%d failed=%d prefixes=%d PASS\n", b.n, frames, failed,
                 std::min(failed, 3) * 128);
}
} // namespace
int main(int argc, char **argv)
{
    try {
        require(argc == 10, "css_sim hx hz p start count seed phase planar legacy");
        Setup e;
        e.init(argv + 1, std::stoi(argv[9]) != 0);
        int start = std::stoi(argv[4]), count = std::stoi(argv[5]);
        require(start >= 0 && count > 0 && start <= 100000000 - count, "range");
        run(e, std::stod(argv[3]), start, count, std::stoi(argv[6]), argv[7], std::stoi(argv[8]) != 0);
        return std::ferror(stdout) ? 2 : 0;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
