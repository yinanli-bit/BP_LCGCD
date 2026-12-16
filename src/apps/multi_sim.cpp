#include "css_experiment.hpp"
#include "bplcgcd/multi_gcd.hpp"
#include <fstream>
using namespace multi;
using namespace experiment;
namespace
{
struct Trial {
    std::string name;
    int design;
    Plan p;
};
std::vector<Trial> load(const char *name)
{
    std::ifstream f(name);
    require(bool(f), "plan");
    std::vector<Trial> plans;
    Trial t;
    int rule, mode;
    auto &p = t.p;
    while (f >> t.name) {
        require(bool(f >> t.design >> p.stored >> p.active >> p.probes >> p.delta >> p.limit >> rule >>
                     mode >> p.touched >> p.cross >> p.gate >> p.groups >> p.feedback >> p.bias >>
                     p.steer) &&
                    t.design >= 0 && t.design <= 6 && rule >= 0 && rule <= 5 && mode >= 0 && mode <= 2,
                "invalid plan");
        p.select = Rule(rule);
        p.mode = Mode(mode);
        plans.push_back(t);
    }
    return plans;
}
void matrices(const Codebook &c, int id)
{
    for (int a = 0; a < 2; a++) {
        int k = 0;
        for (auto &f : c.bank[a]) {
            int p = 0, t = 0, fan = 0, tfan = 0;
            for (int n : f.fanout) {
                p += n;
                fan = std::max(fan, n);
            }
            for (auto &v : f.transform) {
                t += int(v.count());
                tfan = std::max(tfan, int(v.count()));
            }
            Bits mask;
            for (int j : f.pivot)
                mask[j] = 1;
            std::printf("%d,%d,%d,%d,%zu,%zu,%d,%d,%d,%d,%s\n", id, a, k++, c.base.n, f.pivot.size(),
                        f.transform.size(), p, t, fan, tfan, mask.to_string().substr(N - c.base.n).c_str());
        }
    }
}
void emit(int frame, int method, const List &l, const Work &s, const Diagnostics &diag, const Pair &e,
          bool verify, int coverage = -1, int chosen = -1)
{
    std::array<int, 512> slot{};
    int dup = 0, first = 0, minpw = 999;
    for (int i = 0; i < l.count; i++) {
        auto &w = l.items[i].word;
        if (verify) {
            for (int a = 0; a < 2; a++)
                for (auto &h : diag.b.axes[a].H)
                    require(!((h & (a ? (w.z ^ e.z) : (w.x ^ e.x))).count() % 2), "candidate syndrome");
            require(l.items[i].weight == int((w.x | w.z).count()), "weight");
        }
        if (diag.correct(w, e)) {
            if (!first)
                first = i + 1;
            minpw = std::min(minpw, l.items[i].weight);
        }
        auto key = (std::hash<Bits>{}(w.x) + 37 * std::hash<Bits>{}(w.z)) & 511;
        while (slot[key]) {
            auto &v = l.items[slot[key] - 1].word;
            if (w.x == v.x && w.z == v.z) {
                dup++;
                break;
            }
            key = (key + 1) & 511;
        }
        slot[key] = i + 1;
    }
    auto &best = l.items[l.best];
    std::printf(
        "%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%u,%u\n",
        frame, method, !diag.correct(best.word, e), l.count, l.best + 1, first, dup, best.weight,
        first ? minpw : -1, s.local, s.nonzero, s.kept_nonzero, s.local_cmp, s.rank_cmp, s.base_cmp,
        s.head_cmp, s.flips, s.xors, s.reads, s.shared, s.rows, s.columns, s.skipped, s.head, s.projection,
        s.added, s.active_bits, coverage < 0 ? l.stats.comparisons : coverage,
        chosen < 0 ? l.stats.base_reads : chosen, s.selected[0], s.selected[1]);
}
void legacy(Setup &e, int f, const QbpResult &post, const Bank &b, const Input &in, const Diagnostics &d,
            const Pair &err)
{
    std::vector<Pauli> trace(128 * b.n);
    QuantumExactTrace sink{128, trace.data(), nullptr};
    QuantumExactResult result{};
    QuantumExactConfig cfg{128, POSTERIOR_SWT, QUANTUM_STOP_DISABLED};
    require(quantum_exact_search(&e.exact, &cfg, &post, &e.s, &sink, &result) == DECODE_TRUNCATED &&
                result.evaluated == 128,
            "Exact");
    List l;
    for (int i = 0; i < 128; i++)
        l.push(b.pack(&trace[i * b.n]), in, b.n, Score::Posterior);
    require(l.best + 1 == int(result.best_index), "Exact best");
    Work w;
    w.local = int(result.pushes);
    emit(f, -1, l, w, d, err, false);
    l.best = winner(l, l.count, Score::Prior);
    emit(f, -2, l, w, d, err, false);
    for (int i = 0; i < 2; i++) {
        QuantumDecodeResult r{};
        auto st = i ? quantum_bp_lcosd_decode(e.osd, &post, &e.s, &r)
                    : quantum_lcgcd_decode(&e.lc, &post, &e.s, &r);
        require(st == DECODE_TRUNCATED && r.candidate_valid && r.stop_reason == DECODE_STOP_BUDGET &&
                    r.stats.candidates_evaluated == 128,
                "LC");
        std::printf("%d,%d,%d,128,-1,-1,-1,-1,-1,%d,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,%d,%d,0,0\n", f,
                    -3 - i, !d.correct(b.pack(r.recovery), err), int(r.stats.partial_patterns_generated),
                    int(r.stats.trellis_states_visited), int(r.work.path_pool_peak));
    }
}
void run(Setup &e, double p, int start, int count, int seed, const char *path)
{
    Bank b(e.code);
    Diagnostics d(b);
    if (!count) {
        for (int id = 0; id < 7; id++)
            matrices(Codebook(b, Design(id)), id);
        return;
    }
    auto plans = load(path);
    std::unique_ptr<Codebook> books[7];
    for (auto &t : plans)
        if (!books[t.design])
            books[t.design] = std::make_unique<Codebook>(b, Design(t.design));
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
    std::vector<Pauli> physical(b.n), rec(b.n);
    int triggers = 0;
    for (int f = start; f < start + count; f++) {
        require(quantum_depolarizing_sample(p, seed, f, b.n, physical.data()) == QUANTUM_OK &&
                    quantum_code_syndrome(&e.code, physical.data(), b.n, &e.s) == QUANTUM_OK,
                "sample");
        QbpResult post{};
        require(qbp_decode(&e.exact.bp, &cfg, &input, &e.s, &post) == QUANTUM_OK &&
                    post.iterations_used <= 8 && (post.syndrome_matched || post.iterations_used == 8),
                "BP");
        auto err = b.pack(physical.data());
        bool wrong = !post.syndrome_matched || !d.correct(b.pack(post.hard_estimate), err);
        std::printf("%d,0,%d,%d,%d,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0\n", f, wrong,
                    !post.syndrome_matched, int(post.iterations_used));
        if (post.syndrome_matched)
            continue;
        Input in(b, post, e.s);
        bool verify = ++triggers <= 2;
        if (e.osd)
            legacy(e, f, post, b, in, d, err);
        List l;
        css::search(b, in, {128, 16, 8, 12, 256, Order::Soft, Score::Prior, true}, l);
        Work w;
        w.local = l.stats.probes;
        w.nonzero = l.stats.local_ones;
        w.flips = l.stats.flips;
        w.xors = l.stats.xors;
        w.selected[0] = l.stats.selected[0];
        w.selected[1] = l.stats.selected[1];
        emit(f, 1, l, w, d, err, verify);
        // Extra paper audit only, outside the decoder.
        Bits top[2];
        if (books[6])
            for (int a = 0; a < 2; a++) {
                std::vector<int> order(b.n);
                std::iota(order.begin(), order.end(), 0);
                std::stable_sort(order.begin(), order.end(),
                                 [&](int i, int j) { return in.rel[a][i] < in.rel[a][j]; });
                for (int j = int(b.axes[a].bank[0].pivot.size()); j < b.n; j++)
                    top[a][order[j]] = true;
            }
        // Gate plans immediately follow their ungated counterpart.
        int method = 1;
        Pair prior_winner{};
        for (auto &t : plans) {
            Output o;
            multi::search(*books[t.design], in, t.p, o);
            auto &list = o.list;
            auto &picked = list.items[list.best].word;
            if (t.p.gate)
                require(prior_winner.x == picked.x && prior_winner.z == picked.z,
                        "gating changed recovery");
            prior_winner = picked;
            require(list.count + o.work.skipped == t.p.limit &&
                        list.best == winner(list, list.count, Score::Prior),
                    "quota or PW");
            if (verify) {
                auto &win = list.items[list.best].word;
                b.unpack(win, rec.data());
                require(e.good(physical.data(), rec.data()) == d.correct(win, err), "logical verification");
            }
            int maxcover = -1, chosen = -1;
            if (books[6]) {
                maxcover = chosen = 0;
                for (int a = 0; a < 2; a++) {
                    int best = 0;
                    for (int i = 0; i < t.p.stored; i++) {
                        int ct = 0;
                        for (int j : books[t.design]->bank[a][i].free)
                            ct += top[a][j];
                        best = std::max(best, ct);
                        if (o.work.selected[a] >> i & 1)
                            chosen += ct;
                    }
                    maxcover += best;
                }
            }
            emit(f, ++method, list, o.work, d, err, verify, maxcover, chosen);
        }
    }
    std::fprintf(stderr, "n=%d width=%d frames=%d triggers=%d arms=%zu PASS\n", b.n, N, count, triggers,
                 plans.size() + 1);
}
} // namespace
int main(int argc, char **argv)
{
    try {
        require(argc == 9, "multi_sim hx hz p start frames seed plan legacy");
        Setup e;
        e.init(argv + 1, std::stoi(argv[8]) != 0);
        int count = std::stoi(argv[5]), first = std::stoi(argv[4]);
        require(first >= 0 && count >= 0 && first <= 100000000 - count, "range");
        run(e, std::stod(argv[3]), first, count, std::stoi(argv[6]), argv[7]);
        return std::ferror(stdout) ? 2 : 0;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
