// Offline performance reference only. As in tests/quantum_osd_test.cpp,
// include the adapter here to use the original information order and LU solve.
#include "../../../src/decoders/quantum_osd.cpp"
#include "../../../src/apps/css_experiment.hpp"
#include <array>
#include <bitset>

namespace
{
using experiment::require;
using experiment::Setup;
static_assert(QUANTUM_OSD_ORDER == 10);
using Bits = std::bitset<448>;
struct Word {
    Bits x, z;
    Word operator^(const Word &b) const { return {x ^ b.x, z ^ b.z}; }
    bool same(const Word &b) const { return x == b.x && z == b.z; }
    void unpack(std::vector<Pauli> &out) const
    {
        const Pauli values[] = {PAULI_I, PAULI_Z, PAULI_X, PAULI_Y};
        for (size_t j = 0; j < out.size(); ++j)
            out[j] = values[2 * x[j] + z[j]];
    }
};
struct Best {
    size_t cost = SIZE_MAX;
    Word w;
    void visit(const Word &u, size_t weight)
    {
        if (weight < cost) {
            w = u;
            cost = weight;
        }
    }
};
Word assigned(QuantumOsdWorkspace *w, unsigned m)
{
    make_candidate(w, m);
    Word v;
    auto n = w->hard.size() / 2;
    for (size_t i = 0; i < n; i++) {
        v.x[i] = w->candidate[i];
        v.z[i] = w->candidate[i + n];
    }
    return v;
}
// After the same GE, legal completions are affine in the ten information bits.
// Numeric enumeration and first-minimum ties match the original implementation.
std::array<Best, 3> osd(QuantumOsdWorkspace *w, const QbpResult &post, const BitVector &s, bool verify)
{
    require(qbp_posterior_to_swt(&post, w->swt.data()) == QUANTUM_OK, "posterior");
    prepare_information_set(w, &post);
    std::copy_n(s.data, s.length, w->syndrome.begin());
    unsigned hard = 0;
    Word base = assigned(w, 0);
    Word step[10];
    for (int i = 0; i < 10; ++i) {
        hard |= unsigned(w->hard[w->information[i]]) << i;
        step[i] = base ^ assigned(w, 1u << i);
        if (i)
            step[i] = step[i] ^ step[i - 1];
    }
    Word v = base;
    std::array<Best, 3> result{};
    unsigned seen = 0;
    for (unsigned mask = 0; mask < 1024; mask++) {
        // Incrementing a binary counter toggles bits 0 through ctz(mask).
        if (mask)
            v = v ^ step[__builtin_ctz(mask)];
        auto weight = (v.x | v.z).count();
        if (verify)
            require(v.same(assigned(w, mask)), "packed vs direct LU");
        if (mask == hard)
            result[0].visit(v, weight);
        if ((mask >> 7) == (hard >> 7)) {
            result[1].visit(v, weight);
            seen++;
        }
        result[2].visit(v, weight);
    }
    require(seen == 128 && result[0].cost >= result[1].cost && result[1].cost >= result[2].cost,
            "nested lists");
    if (verify) {
        QuantumDecodeResult r{};
        require(quantum_bp_osd_decode(w, &post, &s, &r) == DECODE_SUCCESS && r.syndrome_matched &&
                    r.candidate_valid && r.stats.candidates_evaluated == 1024 && r.cost == result[2].cost,
                "qOSD-10 API");
        std::vector<Pauli> out(post.length);
        result[2].w.unpack(out);
        require(std::equal(out.begin(), out.end(), r.recovery), "qOSD-10 winner");
    }
    return result;
}
void simulate(Setup &e, double p, int first, int count, int seed, int lc_from)
{
    int n = int(e.hx.cols);
    require(n > 0 && n <= 448, "capacity");
    QuantumOsdWorkspace *raw = nullptr;
    require(quantum_osd_init(&raw, &e.code) == DECODE_SUCCESS, "OSD init");
    std::unique_ptr<QuantumOsdWorkspace> w(raw);
    PauliProbabilities prob{};
    double prior[3];
    require(quantum_depolarizing_probabilities(p, &prob) == QUANTUM_OK &&
                quantum_prior_llr(&prob, prior) == QUANTUM_OK,
            "channel");
    std::vector<double> llr(n, prior[0]);
    QbpPrior input{size_t(n), llr.data(), llr.data(), llr.data()};
    QbpConfig cfg{};
    cfg.max_iterations = 8;
    cfg.nms_scale = .625;
    cfg.fixed_iterations = false;
    std::vector<Pauli> err(n), rec(n);
    int triggered = 0, lc_calls = 0;
    for (int f = first; f < first + count; f++) {
        require(quantum_depolarizing_sample(p, seed, f, n, err.data()) == QUANTUM_OK &&
                    quantum_code_syndrome(&e.code, err.data(), n, &e.s) == QUANTUM_OK,
                "sample");
        QbpResult post{};
        require(qbp_decode(&e.exact.bp, &cfg, &input, &e.s, &post) == QUANTUM_OK &&
                    post.iterations_used <= 8 && (post.syndrome_matched || post.iterations_used == 8),
                "BP");
        if (post.syndrome_matched) {
            int wrong = !e.good(err.data(), post.hard_estimate);
            std::printf("%d,%d,0,%d,%d,%d,%d,%d\n", f, wrong, int(post.iterations_used), wrong, wrong,
                        wrong, wrong);
            continue;
        }
        auto best = osd(w.get(), post, e.s, ++triggered == 1);
        int wrong[3];
        for (int i = 0; i < 3; i++) {
            best[i].w.unpack(rec);
            wrong[i] = !e.good(err.data(), rec.data());
        }
        int lc = -1;
        if (f >= lc_from) {
            QuantumDecodeResult r{};
            require(e.osd && quantum_bp_lcosd_decode(e.osd, &post, &e.s, &r) == DECODE_TRUNCATED &&
                        r.candidate_valid && r.stats.candidates_evaluated == 128 &&
                        r.stop_reason == DECODE_STOP_BUDGET,
                    "LCOSD budget");
            lc = !e.good(err.data(), r.recovery);
            lc_calls++;
        }
        std::printf("%d,1,1,8,%d,%d,%d,%d\n", f, wrong[0], wrong[1], wrong[2], lc);
    }
    std::fprintf(stderr, "n=%d frames=%d triggered=%d direct_masks=%d new_lcosd=%d PASS\n", n, count,
                 triggered, triggered ? 1024 : 0, lc_calls);
}
} // namespace
int main(int argc, char **argv)
{
    try {
        require(argc == 8, "simulate hx hz p first count seed first_new_lcosd");
        auto first = std::stoi(argv[4]), count = std::stoi(argv[5]), start = std::stoi(argv[7]);
        require(first >= 0 && count > 0 && first <= 100000000 - count && start >= 0, "range");
        Setup e;
        e.init(argv + 1, first + count > start);
        simulate(e, std::stod(argv[3]), first, count, std::stoi(argv[6]), start);
        return std::ferror(stdout) ? 2 : 0;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
