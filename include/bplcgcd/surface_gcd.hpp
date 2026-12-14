#pragma once
extern "C" {
#include "bplcgcd/quantum_decoder.h"
}
#include <array>
#include <bitset>
#include <vector>

namespace surface
{
// Bit i is X_i, n+i is Z_i. Storage is bounded at d13.
constexpr int N = 313, K = 314, L = 256, Radius = 5;
using Word = std::bitset<2 * N>;
struct Graph {
    int n, d, r;
    struct Path {
        int end, length;
        std::array<int, Radius> edge;
    };
    std::vector<std::vector<Path>> paths;
    std::array<Word, 2 * N> checks;
    std::array<Word, 26> cuts;
    explicit Graph(const QuantumCode &code, int radius = Radius);
    Word syndrome(const Word &x) const;
    int label(const Word &x) const; // absolute cut parities, compare only within a syndrome
    Word pack(const Pauli *p) const;
    void unpack(const Word &x, Pauli *p) const;
};

// Built offline only. transform maps a measured syndrome to a pivot-only word.
// generators are systematic homogeneous codewords, one per free column.
struct Basis {
    int k;
    std::array<int, K> free{};
    std::array<Word, K> generator;
    std::array<Word, N> transform;
    Basis(const Graph &, const QuantumCode &, int cut = -1, int zcut = -1);
    Word encode(const Word &s, const Word &reference) const;
};

struct Soft {
    Word hard;
    std::array<double, 2 * N> rel{};
    std::array<PauliSwt, N> swt{};
    Soft(const Graph &, const QbpResult &);
};

struct Projection {
    Word ref;
    int before = 0, after = 0;
    Projection(const Graph &, const Soft &, const Word &syndrome, int radius, int rounds = 3,
               bool weighted = true);
};

struct Scores {
    int pw;
    double swt;
};
Scores score(const Graph &, const Soft &, const Word &);
std::array<double, 4> vote(const Graph &, const Soft &, const Word &s, const Word &reference);

struct Entry {
    Word word;
    int flips = 0, xors = 0;
    double partial = 0;
    Scores cost{};
    int label = 0;
};
struct List {
    std::array<Entry, L> items;
    int count = 0;
    void add(const Graph &, const Soft &, const Word &, int flips, int xors, double partial);
};
enum class Metric { Weight, Posterior, Mix, Vote, Mass, Sector };
struct Decision {
    int best, used;
};
Decision choose(const List &, int limit, Metric, const std::array<double, 4> &votes);

// block=0 gives straight cuts. Each independent block may detour one track.
std::array<double, 4> strips(const Graph &, const Soft &, const Word &, int block, int bits = 0);

enum class Order { Orb, Shift, Chase, Four };
struct Pattern {
    std::array<int, 4> ranks{};
    int weight = 0;
    int key = 0;
    unsigned mask = 0;
};
struct Schedule {
    Order order;
    int q, h, count;
    std::array<Pattern, L> rom;
    // Offline. Four reserves the zero and three logical masks first.
    Schedule(Order, int top, int max_weight, int limit);
};
struct Anchors {
    int x = -1, z = -1;
    Anchors(const Graph &, const Basis &);
};
std::array<double, 4> evidence(const Graph &, const Soft &, const Word &, int bits = 0);
double quantize(double x, int bits);
struct Search {
    List list;
    Decision decision{};
    int comparisons = 0;
    // One call per failed posterior. The returned trace is for evaluation only.
    // No GE, online allocation or dynamic candidate queue.
    void run(const Graph &, const Basis &, const Anchors &, const Soft &, const Word &, const Schedule &,
             Metric, int bits = 0, bool early = false);
};

// Bounded single-alpha entry point. The caller initializes BP and offline tables once.
struct Recovery {
    Word word;
    int iterations, candidates;
};
Recovery decode(QbpWorkspace &, const QbpConfig &, const QbpPrior &, const BitVector &, const Graph &,
                const Basis &, const Anchors &, const Schedule &, Metric, int bits, bool early,
                Search &workspace);

struct Bank {
    std::vector<Basis> bases;
    std::vector<Anchors> anchors;
    std::array<std::array<int, 2>, 16> cuts;
    Bank(const Graph &, const QuantumCode &);
    int select(const Graph &, const Soft &, int stored, bool weakest) const;
};
} // namespace surface
