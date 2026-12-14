#include "bplcgcd/surface_gcd.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace surface
{
static void check(bool condition, const char *what)
{
    if (!condition)
        throw std::invalid_argument(what);
}
Graph::Graph(const QuantumCode &code, int radius)
    : n(code.graph.cols), d(int((std::sqrt(2. * n - 1) + 1) / 2)), r(n - 1)
{
    check(n <= N && d >= 3 && d % 2 && d * d + (d - 1) * (d - 1) == n && code.hsyn.rows == size_t(r) &&
              code.hsyn.cols == size_t(2 * n) && radius >= 0 && radius <= Radius,
          "planar geometry");
    std::vector<std::vector<std::pair<int, int>>> graph(r);
    for (int j = 0; j < 2 * n; ++j) {
        int a = -1, b = -1;
        for (int i = 0; i < r; ++i)
            if (code.hsyn.data[i * 2 * n + j]) {
                checks[j].set(i);
                if (a < 0)
                    a = i;
                else {
                    check(b < 0, "incidence degree");
                    b = i;
                }
            }
        check(a >= 0, "unconnected qubit");
        graph[a].push_back({b, j});
        if (b >= 0)
            graph[b].push_back({a, j});
    }
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            cuts[i].set(j * d + i);
            cuts[d + i].set(n + i * d + j);
        }
    for (int i = 0; i < 2 * d; ++i)
        check(syndrome(i < d ? (cuts[i] << n) : (cuts[i] >> n)).none(), "logical string orientation");
    // Short simple paths. A virtual boundary can terminate any number of paths.
    paths.resize(r);
    for (int i = 0; i < r; ++i) {
        Path p{};
        Word visited;
        auto explore = [&](auto &&self, int u, int depth) -> void {
            if (depth >= radius || depth >= Radius)
                return;
            visited.set(u);
            for (auto [v, j] : graph[u]) {
                if (v >= 0 && visited[v])
                    continue;
                p.edge[depth] = j;
                p.end = v;
                p.length = depth + 1;
                paths[i].push_back(p);
                if (v >= 0)
                    self(self, v, depth + 1);
            }
            visited.reset(u);
        };
        explore(explore, i, 0);
    }
}
Word Graph::syndrome(const Word &x) const
{
    Word result;
    for (int j = 0; j < 2 * n; ++j)
        if (x[j])
            result ^= checks[j];
    return result;
}
int Graph::label(const Word &x) const
{
    return int((cuts[0] & x).count() % 2) + 2 * int((cuts[d] & x).count() % 2);
}
Word Graph::pack(const Pauli *p) const
{
    Word w;
    for (int i = 0; i < n; ++i) {
        w[i] = p[i] == PAULI_X || p[i] == PAULI_Y;
        w[i + n] = p[i] == PAULI_Z || p[i] == PAULI_Y;
    }
    return w;
}
static Pauli pauli(bool x, bool z) { return x ? (z ? PAULI_Y : PAULI_X) : (z ? PAULI_Z : PAULI_I); }
void Graph::unpack(const Word &w, Pauli *p) const
{
    for (int i = 0; i < n; ++i)
        p[i] = pauli(w[i], w[n + i]);
}
Basis::Basis(const Graph &g, const QuantumCode &code, int cut, int zcut) : k(g.n + 1)
{
    const int n = g.n, r = g.r;
    check(code.hsyn.data && code.hsyn.rows == size_t(r) && code.hsyn.cols == size_t(2 * n), "basis shape");
    std::vector<int> order(2 * n);
    std::iota(order.begin(), order.end(), 0);
    if (cut >= 0) {
        if (zcut < 0)
            zcut = cut;
        check(cut < g.d && zcut < g.d, "cut");
        std::stable_partition(order.begin(), order.end(), [&](int j) {
            int i = j % n;
            return i < g.d * g.d && (j < n ? i % g.d != cut : i / g.d != zcut);
        });
    }
    std::vector<uint8_t> data(r * 2 * n);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < 2 * n; ++j)
            data[i * 2 * n + j] = code.hsyn.data[i * 2 * n + order[j]];
    BinaryMatrix a{size_t(r), size_t(2 * n), data.data()};
    BinarySystematic f{};
    check(binary_matrix_systematize(&a, &f) == GF2_OK, "offline systematize");
    if (f.rank != size_t(r)) {
        binary_systematic_free(&f);
        throw std::invalid_argument("rank");
    }
    for (int j = 0; j < k; ++j) {
        free[j] = order[f.sys_to_orig[r + j]];
        generator[j].set(free[j]);
        for (int i = 0; i < r; ++i)
            if (f.reduced.data[i * 2 * n + r + j])
                generator[j].set(order[f.sys_to_orig[i]]);
    }
    for (int j = 0; j < r; ++j)
        for (int i = 0; i < r; ++i)
            if (f.row_transform.data[i * r + j])
                transform[j].set(order[f.sys_to_orig[i]]);
    binary_systematic_free(&f);
    for (int j = 0; j < k; ++j)
        check(g.syndrome(generator[j]).none(), "invalid homogeneous column");
    for (int i = 0; i < r; ++i)
        check(g.syndrome(transform[i]) == Word().set(i), "invalid transform");
}
Word Basis::encode(const Word &s, const Word &reference) const
{
    Word y;
    for (int i = 0; i < k - 2; ++i)
        if (s[i])
            y ^= transform[i];
    for (int j = 0; j < k; ++j)
        if (reference[free[j]])
            y ^= generator[j];
    return y;
}
Soft::Soft(const Graph &g, const QbpResult &post)
{
    check(post.length == size_t(g.n) && !post.syndrome_matched && !post.quantization,
          "failed floating posterior required");
    std::array<uint8_t, 2 * N> x{};
    BitVector h{size_t(2 * g.n), x.data()};
    std::array<PartialSwt, N> partial;
    check(qbp_posterior_to_swt(&post, swt.data()) == QUANTUM_OK &&
              quantum_swt_to_partial(swt.data(), g.n, partial.data(), &h, rel.data()) == QUANTUM_OK,
          "posterior");
    for (int i = 0; i < 2 * g.n; ++i)
        hard[i] = x[i];
}
Projection::Projection(const Graph &g, const Soft &a, const Word &s, int radius, int rounds, bool weighted)
    : ref(a.hard)
{
    Word live = s ^ g.syndrome(ref);
    before = live.count();
    std::array<const Graph::Path *, N> choice{};
    for (int t = 0; t < rounds && live.any(); ++t) {
        for (int i = 0; i < g.r; ++i)
            if (live[i]) {
                double best = INFINITY;
                choice[i] = nullptr;
                for (auto &p : g.paths[i]) {
                    if (p.length > radius || (p.end >= 0 && !live[p.end]))
                        continue;
                    double c = .25 * p.length;
                    if (weighted)
                        for (int j = 0; j < p.length; ++j)
                            c += a.rel[p.edge[j]];
                    if (p.end < 0)
                        c *= 1.6;
                    if (c < best) {
                        best = c;
                        choice[i] = &p;
                    }
                }
            }
        Word removed;
        for (int i = 0; i < g.r; ++i)
            if (live[i] && choice[i]) {
                auto &p = *choice[i];
                int v = p.end;
                if (v >= 0) {
                    if (i > v || !choice[v] || choice[v]->end != i)
                        continue;
                    removed.set(v);
                }
                removed.set(i);
                for (int j = 0; j < p.length; ++j)
                    ref.flip(p.edge[j]);
            }
        live ^= removed;
    }
    after = live.count();
}
Scores score(const Graph &g, const Soft &a, const Word &w)
{
    Scores b{};
    for (int j = 0; j < g.n; ++j) {
        auto p = pauli(w[j], w[g.n + j]);
        b.pw += p != PAULI_I;
        b.swt += a.swt[j].w[p];
    }
    return b;
}
std::array<double, 4> vote(const Graph &g, const Soft &a, const Word &s, const Word &ref)
{
    // Adjacent cuts differ by the sum of one stripe of checks.
    std::array<double, 4> loss{};
    for (int axis = 0; axis < 2; ++axis) {
        int shift = 0;
        for (int i = 0; i < g.d; ++i) {
            double weight = INFINITY;
            for (int j = 0; j < g.d; ++j)
                weight = std::min(weight, a.rel[axis ? g.n + i * g.d + j : j * g.d + i]);
            int expected = shift ^ ((ref & g.cuts[axis * g.d + i]).count() % 2);
            for (int c = 0; c < 4; ++c)
                if (((c >> axis) & 1) != expected)
                    loss[c] += weight;
            if (i + 1 < g.d)
                for (int j = 0; j < g.d; ++j)
                    shift ^= s[axis ? i * g.d + j : g.r / 2 + j * (g.d - 1) + i];
        }
    }
    return loss;
}

void List::add(const Graph &g, const Soft &a, const Word &x, int flips, int xors, double partial)
{
    check(count < L, "list capacity");
    items[count++] = {x, flips, xors, partial, score(g, a, x), g.label(x)};
}

Decision choose(const List &list, int limit, Metric mode, const std::array<double, 4> &votes)
{
    check(limit > 0 && limit <= list.count, "prefix");
    double best = INFINITY;
    int index = 0;
    double minvote = INFINITY;
    if (mode == Metric::Sector)
        for (int i = 0; i < limit; ++i)
            minvote = std::min(minvote, votes[list.items[i].label]);
    std::array<double, 4> mass{};
    if (mode == Metric::Mass) {
        int base = N;
        for (int i = 0; i < limit; ++i)
            base = std::min(base, list.items[i].cost.pw);
        for (int i = 0; i < limit; ++i) {
            auto &e = list.items[i];
            mass[e.label] += std::exp(-3. * (e.cost.pw - base));
        }
    }
    for (int i = 0; i < limit; ++i) {
        auto &e = list.items[i];
        double c = e.cost.swt;
        switch (mode) {
        case Metric::Weight:
            c = e.cost.pw;
            break;
        case Metric::Posterior:
            break;
        case Metric::Mix:
            c += 3. * e.cost.pw;
            break;
        case Metric::Sector:
            if (votes[e.label] > minvote)
                continue;
            break;
        case Metric::Vote:
            c += 4. * votes[e.label];
            break;
        case Metric::Mass:
            if (mass[e.label] < *std::max_element(mass.begin(), mass.end()))
                continue;
            c = e.cost.pw;
            break;
        }
        if (c < best) {
            best = c;
            index = i;
        }
    }
    return {index, limit};
}

std::array<double, 4> strips(const Graph &g, const Soft &a, const Word &s, int block, int bits)
{
    check(block >= 0 && block <= g.d && bits >= 0 && bits <= 8, "strip parameters");
    const int d = g.d;
    auto rel = [&](int k) { return quantize(a.rel[k], bits); };
    std::array<double, 4> loss{};
    for (int axis = 0; axis < 2; ++axis) {
        auto grid = [&](int row, int col) { return axis ? g.n + col * d + row : row * d + col; };
        auto face = [&](int row, int col) { return axis ? col * d + row : g.r / 2 + row * (d - 1) + col; };
        auto bridge = [&](int row, int col) {
            return axis * g.n + d * d + (axis ? col * (d - 1) + row : row * (d - 1) + col);
        };
        int shift = 0;
        for (int col = 0; col < d; ++col) {
            double weight = INFINITY;
            int sign = shift;
            for (int start = 0; start < d; start += block ? block : d) {
                int end = block ? std::min(d, start + block) : d;
                double best = -1;
                int parity = 0;
                for (int delta : {0, -1, 1}) {
                    int v = col + delta;
                    if (v < 0 || v >= d || (!block && delta))
                        continue;
                    int p = 0, edge = std::min(v, col);
                    double w = INFINITY;
                    auto include = [&](int k) {
                        p ^= a.hard[k];
                        w = std::min(w, rel(k));
                    };
                    for (int r = start; r < end; ++r) {
                        include(grid(r, v));
                        if (delta)
                            p ^= s[face(r, edge)];
                    }
                    if (delta && start)
                        include(bridge(start - 1, edge));
                    if (delta && end < d)
                        include(bridge(end - 1, edge));
                    if (w > best) {
                        best = w;
                        parity = p;
                    }
                }
                sign ^= parity;
                weight = std::min(weight, best);
            }
            for (int c = 0; c < 4; ++c)
                if (((c >> axis) & 1) != sign)
                    loss[c] += weight;
            if (col + 1 < d)
                for (int r = 0; r < d; ++r)
                    shift ^= s[face(r, col)];
        }
    }
    return loss;
}

Schedule::Schedule(Order kind, int top, int max_weight, int limit)
    : order(kind), q(top), h(max_weight), count(limit)
{
    check(q >= 0 && q <= 24 && h >= 0 && h <= 4 && h <= q && limit > 0 && limit <= L, "LUT geometry");
    check(order != Order::Four || limit >= 4, "four slots required");
    std::vector<Pattern> patterns;
    Pattern p;
    // Only combinations up to h. No enumeration of the entire free space.
    auto generate = [&](auto &&self, int next, int w, int key, unsigned mask) -> void {
        p.weight = w;
        p.key = key;
        p.mask = mask;
        if (w || order != Order::Four)
            patterns.push_back(p);
        if (w >= h || w >= 4)
            return;
        for (int j = next; j < q; ++j) {
            p.ranks[w] = j;
            self(self, j + 1, w + 1, key + j + 1 + (order == Order::Shift ? 2 : 0), mask | (1u << j));
        }
    };
    generate(generate, 0, 0, 0, 0);
    std::sort(patterns.begin(), patterns.end(), [&](auto &a, auto &b) {
        if (order == Order::Chase && a.weight != b.weight)
            return a.weight < b.weight;
        if (a.key != b.key)
            return a.key < b.key;
        return a.mask < b.mask;
    });
    int start = order == Order::Four ? 4 : 0;
    check(count - start <= int(patterns.size()), "not enough patterns");
    std::copy_n(patterns.begin(), count - start, rom.begin() + start);
}
Anchors::Anchors(const Graph &g, const Basis &b)
{
    for (int j = 0; j < b.k; ++j) {
        int type = g.label(b.generator[j]);
        if (type == 1 && x == -1)
            x = j;
        if (type == 2 && z == -1)
            z = j;
    }
    check(x >= 0 && z >= 0, "missing logical generators");
}
double quantize(double x, int bits)
{
    check(bits == 0 || bits == 4 || bits == 6 || bits == 8, "reliability width");
    if (!bits)
        return x;
    return std::min(double((1 << bits) - 1), std::floor(x * (1 << bits) / 8 + .5));
}
std::array<double, 4> evidence(const Graph &g, const Soft &a, const Word &s, int bits)
{
    auto total = strips(g, a, s, 0, bits);
    if (g.d >= 7)
        for (int block : {2, 3, 4}) {
            auto v = strips(g, a, s, block, bits);
            for (int k = 0; k < 4; ++k)
                total[k] += v[k];
        }
    return total;
}
void Search::run(const Graph &g, const Basis &b, const Anchors &anchors, const Soft &a, const Word &s,
                 const Schedule &sched, Metric mode, int bits, bool early)
{
    bool four = sched.order == Order::Four;
    check(!early || (four && mode == Metric::Sector), "early stop only after sector coverage");
    check(sched.q <= b.k - (four ? 2 : 0) && b.k == g.n + 1 && (s >> g.r).none(), "search dimensions");
    check(anchors.x >= 0 && anchors.x < b.k && anchors.z >= 0 && anchors.z < b.k &&
              (!four || (g.label(b.generator[anchors.x]) == 1 && g.label(b.generator[anchors.z]) == 2)),
          "incompatible anchors");
    check(mode == Metric::Weight || mode == Metric::Posterior || mode == Metric::Sector, "hardware score");
    std::array<double, 4> votes{};
    if (mode == Metric::Sector)
        votes = evidence(g, a, s, bits);
    int limit = sched.count;
    if (early && std::count(votes.begin(), votes.end(), *std::min_element(votes.begin(), votes.end())) == 1)
        limit = 4; // logical outcome only; the lowest-cost representative can change
    int top[24] = {};
    double reliability[24] = {};
    comparisons = 0;
    if (!four || limit > 4) {
        int filled = 0;
        for (int j = 0; j < b.k; ++j) {
            if (four && (j == anchors.x || j == anchors.z))
                continue;
            double w = quantize(a.rel[b.free[j]], bits);
            int u = filled;
            while (u > 0) {
                ++comparisons;
                if (reliability[u - 1] <= w)
                    break;
                if (u < sched.q) {
                    top[u] = top[u - 1];
                    reliability[u] = reliability[u - 1];
                }
                --u;
            }
            if (u < sched.q) {
                top[u] = j;
                reliability[u] = w;
            }
            if (filled < sched.q)
                ++filled;
        }
    }
    list.count = 0;
    Word base = b.encode(s, a.hard);
    for (int i = 0; i < limit; ++i) {
        auto &p = sched.rom[i];
        Word w = base;
        int weight = 0, xors = 0;
        double cost = 0;
        auto flip = [&](int j) {
            w ^= b.generator[j];
            ++weight;
            xors += b.generator[j].count() - 1;
            cost += a.rel[b.free[j]];
        };
        if (four && i < 4) {
            if (i & 1)
                flip(anchors.x);
            if (i & 2)
                flip(anchors.z);
        } else
            for (int t = 0; t < p.weight; ++t)
                flip(top[p.ranks[t]]);
        list.add(g, a, w, weight, xors, cost);
    }
    decision = choose(list, limit, mode, votes);
}

Recovery decode(QbpWorkspace &bp, const QbpConfig &config, const QbpPrior &prior, const BitVector &measured,
                const Graph &g, const Basis &b, const Anchors &anchors, const Schedule &table, Metric mode,
                int bits, bool early, Search &workspace)
{
    check(!config.fixed_iterations && !config.quantization && measured.length == size_t(g.r) &&
              prior.length == size_t(g.n),
          "bounded floating BP required");
    QbpResult post{};
    check(qbp_decode(&bp, &config, &prior, &measured, &post) == QUANTUM_OK, "BP");
    workspace.list.count = 0;
    workspace.decision = {};
    if (post.syndrome_matched)
        return {g.pack(post.hard_estimate), int(post.iterations_used), 0};
    check(post.iterations_used == config.max_iterations, "incomplete BP");
    Word s;
    for (int j = 0; j < g.r; ++j)
        s[j] = measured.data[j];
    Soft a(g, post);
    workspace.run(g, b, anchors, a, s, table, mode, bits, early);
    return {workspace.list.items[workspace.decision.best].word, int(post.iterations_used),
            workspace.decision.used};
}

Bank::Bank(const Graph &g, const QuantumCode &code)
{
    check(g.d >= 5, "bank requires d>=5");
    std::array<int, 4> offset{g.d / 2, g.d / 4, 3 * g.d / 4, 0};
    bases.reserve(16);
    anchors.reserve(16);
    for (int m = 0; m < 16; ++m) {
        int x = offset[m % 4], z = offset[(m % 4 + m / 4) % 4];
        cuts[m] = {x, z};
        bases.emplace_back(g, code, x, z);
        anchors.emplace_back(g, bases.back());
    }
}
int Bank::select(const Graph &g, const Soft &a, int stored, bool weakest) const
{
    check(stored == 1 || stored == 4 || stored == 8 || stored == 16, "bank size");
    int best = 0;
    double high = -1;
    // The interstitial positions are common to every free set. Only the
    // d X and d Z bits on the two omitted tracks affect the sum.
    for (int m = 0; m < stored; ++m) {
        double value = 0;
        for (int axis = 0; axis < 2; ++axis) {
            double v = weakest ? INFINITY : 0;
            int c = cuts[m][axis];
            for (int j = 0; j < g.d; ++j) {
                double w = quantize(a.rel[axis ? g.n + c * g.d + j : j * g.d + c], 6);
                v = weakest ? std::min(v, w) : v + w;
            }
            value += v;
        }
        if (value > high) {
            best = m;
            high = value;
        }
    }
    return best;
}
} // namespace surface
