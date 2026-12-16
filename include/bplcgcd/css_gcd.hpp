#pragma once
extern "C" {
#include "bplcgcd/quantum_decoder.h"
}
#include <array>
#include <bitset>
#include <vector>

namespace css
{
#if defined(BPLCGCD_CSS_WIDTH)
constexpr int N = BPLCGCD_CSS_WIDTH; // isolated wider P3 binaries
#else
constexpr int N = 192;
#endif
constexpr int MaxBases = 16, MaxL = 256, MaxProbes = 256;
using Bits = std::bitset<N>;
struct Pair {
    Bits x, z;
};
struct Basis {
    std::vector<int> free, pivot;
    std::vector<Bits> generator, transform;
    std::vector<int> fanout;
    Bits encode(const Bits &s, const Bits &a) const;
};
struct Axis {
    std::vector<int> checks;
    std::vector<Bits> H, dependencies;
    std::vector<Basis> bank;
};
struct Bank {
    const QuantumCode *code;
    int n;
    std::array<Axis, 2> axes;
    std::array<unsigned, MaxProbes> patterns;
    explicit Bank(const QuantumCode &, int stored = MaxBases); // offline only
    Pair pack(const Pauli *) const;
    void unpack(const Pair &, Pauli *) const;
};
struct Input {
    std::array<PauliSwt, N> weights;
    std::array<Bits, 2> hard, s;
    std::array<std::array<double, N>, 2> rel;
    Input(const Bank &, const QbpResult &, const BitVector &);
};
enum class Order { Orb, Chase, Soft, Hard };
enum class Score { Posterior, Prior, Mixed, Tie };
struct Config {
    int limit = 128, stored = 1, active = 1, delta = 0, probes = 128;
    Order order = Order::Orb;
    Score score = Score::Posterior;
    bool select = false;
    double stop = -1;
    int anchor_bias = 0;
    bool touched = false;
    // Use half the per-axis quota to condition on the opposite provisional word.
    bool condition = false;
    bool cube = false;
    bool diagonal = false;
    double history = 0;
    int bound_blocks = 0; // Exact weight-only gating, no SWT tie-break
};
struct Entry {
    Pair word;
    int weight;
    double swt;
};
struct Stats {
    int probes = 0, local_ones = 0, discarded = 0, flips = 0, xors = 0, base_reads = 0;
    int comparisons = 0, last_batch = 0;
    unsigned selected[2] = {};
};
struct List {
    int count = 0, best = -1;
    Stats stats{};
    std::array<Entry, MaxL> items;
    void push(const Pair &, const Input &, int n, Score);
};
double cost(const Entry &, Score);
int winner(const List &, int used, Score);
// Optional last-two APP blend for ranking only. Requires the workspace
// immediately after a failed unquantized QNMS call.
Input rank_input(const Bank &, const QbpResult &, const BitVector &, const QbpWorkspace &, const QbpPrior &,
                 double previous);
void search(const Bank &, const Input &, const Config &, List &);
struct Result {
    Pair word;
    int iterations, evaluated;
};
Result decode(const Bank &, QbpWorkspace &, const QbpConfig &, const QbpPrior &, const BitVector &,
              const Config &, List &workspace);
} // namespace css
