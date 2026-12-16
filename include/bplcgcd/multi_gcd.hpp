#pragma once
#include "bplcgcd/css_gcd.hpp"
namespace multi
{
using namespace css;
enum class Design { Random, Short, Balanced, Hybrid, Complement, Clip, Reed };
enum class Rule { Risk, Sum, Minimum, Coverage, Fixed, Residual };
enum class Mode { Prefix, Join, Direct };
struct Plan {
    int stored = 16, active = 8, probes = 64, delta = 12, limit = 128;
    Rule select = Rule::Risk;
    Mode mode = Mode::Prefix;
    bool touched = false, cross = false, gate = false;
    int groups = 1, feedback = 0, bias = 0;
    bool steer = false;
};
struct Codebook {
    const Bank &base;
    std::array<std::vector<Basis>, 2> bank;
    std::array<std::vector<std::array<int, N>>, 2> index;
    std::array<unsigned, 256> tails;
    explicit Codebook(const Bank &, Design);
};
struct Work {
    int local = 0, nonzero = 0, kept_nonzero = 0, local_cmp = 0, rank_cmp = 0, base_cmp = 0, head_cmp = 0;
    int flips = 0, xors = 0, reads = 0, shared = 0, rows = 0, columns = 0, skipped = 0;
    int head = 0, projection = 0, added = 0, active_bits = 0;
    unsigned selected[2] = {};
};
struct Output {
    List list;
    Work work;
};
void search(const Codebook &, const Input &, const Plan &, Output &);
Result decode(const Codebook &, QbpWorkspace &, const QbpConfig &, const QbpPrior &, const BitVector &,
              const Plan &, Output &);
} // namespace multi
