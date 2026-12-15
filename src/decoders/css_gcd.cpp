#include "bplcgcd/css_gcd.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace css
{
namespace
{
void check(bool ok, const char *what)
{
    if (!ok)
        throw std::invalid_argument(what);
}
int pauli(bool x, bool z) { return x ? (z ? PAULI_Y : PAULI_X) : (z ? PAULI_Z : PAULI_I); }

// Fisher-Yates with a specified integer stream for reproducible offline banks.
unsigned step(unsigned &seed)
{
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed;
}
Basis make_basis(const std::vector<Bits> &h, int n, int id, std::vector<Bits> &dependencies)
{
    int m = int(h.size());
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    if (id) {
        unsigned seed = 0x7ad115d3u + id * 0x9e3779b9u;
        for (int j = n - 1; j > 0; --j)
            std::swap(perm[j], perm[step(seed) % (j + 1)]);
    }
    std::vector<uint8_t> data(m * n);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            data[i * n + j] = h[i][perm[j]];
    BinaryMatrix matrix{size_t(m), size_t(n), data.data()};
    struct System {
        BinarySystematic f{};
        ~System() { binary_systematic_free(&f); }
    } sys;
    auto &f = sys.f;
    check(binary_matrix_systematize(&matrix, &f) == GF2_OK, "CSS offline reduction");
    int r = int(f.rank);
    check(r > 0 && n - r >= 12, "CSS bank requires rank > 0 and at least 12 free columns per axis");
    if (id == 0)
        for (int i = r; i < m; i++) {
            Bits v;
            for (int j = 0; j < m; j++)
                v[j] = f.row_transform.data[i * m + j];
            dependencies.push_back(v);
        }
    Basis b;
    b.transform.resize(m);
    for (int i = 0; i < r; i++) {
        int k = perm[f.sys_to_orig[i]];
        b.pivot.push_back(k);
        for (int j = 0; j < m; j++)
            b.transform[j][k] = f.row_transform.data[i * m + j];
    }
    for (int j = r; j < n; j++) {
        int k = perm[f.sys_to_orig[j]];
        b.free.push_back(k);
        Bits g;
        g[k] = true;
        for (int i = 0; i < r; i++)
            g[b.pivot[i]] = f.reduced.data[i * n + j];
        b.generator.push_back(g);
        b.fanout.push_back(int(g.count()) - 1);
    }
    return b;
}

void validate(const Bank &b, const Config &c)
{
    check(c.limit >= 4 && c.limit <= MaxL && c.active >= 1 && c.stored >= c.active &&
              c.stored <= int(b.axes[0].bank.size()) && c.limit % (2 * c.active) == 0 && c.delta >= 0 &&
              c.delta <= 32 && c.probes >= c.limit / (2 * c.active) && c.probes <= MaxProbes &&
              (!c.condition || c.limit % (4 * c.active) == 0) && std::isfinite(c.stop),
          "CSS schedule");
    check(c.history >= 0 && c.history <= 1 && c.anchor_bias >= 0 && c.anchor_bias <= 8, "CSS weights");
    check(!c.bound_blocks || (c.bound_blocks >= 1 && c.bound_blocks <= 8 && c.score == Score::Prior &&
                              c.limit % 16 == 0 && !c.diagonal && c.stop < 0),
          "PW-only block bound");
    for (auto &a : b.axes)
        check(c.delta <= int(a.bank[0].pivot.size()), "too many checks");
}
} // namespace

Bank::Bank(const QuantumCode &h, int stored) : code(&h), n(int(h.hx.cols))
{
    check(h.hx.data && h.hz.data && h.hx.cols <= N && stored > 0 && stored <= MaxBases,
          "CSS bank geometry");
    for (size_t i = 0; i < h.hx.rows; i++) {
        Bits x, z;
        for (int j = 0; j < n; j++) {
            x[j] = h.hx.data[i * n + j];
            z[j] = h.hz.data[i * n + j];
        }
        check(!(x.any() && z.any()), "non-CSS row");
        auto &a = axes[x.any() ? 1 : 0];
        a.checks.push_back(int(i));
        a.H.push_back(x | z);
    }
    for (auto &a : axes) {
        check(!a.H.empty() && a.H.size() <= N, "CSS check capacity");
        for (int i = 0; i < stored; i++)
            a.bank.push_back(make_basis(a.H, n, i, a.dependencies));
    }
    std::vector<std::pair<int, unsigned>> order;
    for (unsigned m = 0; m < 4096; m++) {
        if (std::bitset<12>(m).count() > 4)
            continue;
        int sum = 0;
        for (int j = 0; j < 12; j++)
            if (m >> j & 1)
                sum += j + 1;
        order.emplace_back(sum, m);
    }
    std::sort(order.begin(), order.end());
    for (int i = 0; i < MaxProbes; i++)
        patterns[i] = order[i].second;
}
Pair Bank::pack(const Pauli *p) const
{
    Pair v;
    for (int i = 0; i < n; i++) {
        v.x[i] = p[i] == PAULI_X || p[i] == PAULI_Y;
        v.z[i] = p[i] == PAULI_Z || p[i] == PAULI_Y;
    }
    return v;
}
void Bank::unpack(const Pair &v, Pauli *p) const
{
    for (int i = 0; i < n; i++)
        p[i] = Pauli(pauli(v.x[i], v.z[i]));
}
Bits Basis::encode(const Bits &s, const Bits &a) const
{
    Bits w;
    for (size_t i = 0; i < transform.size(); ++i)
        if (s[i])
            w ^= transform[i];
    for (size_t j = 0; j < free.size(); ++j)
        if (a[free[j]])
            w ^= generator[j];
    return w;
}
Input::Input(const Bank &b, const QbpResult &p, const BitVector &y)
{
    check(p.length == size_t(b.n) && !p.syndrome_matched && y.length == b.code->hx.rows && y.data,
          "CSS posterior");
    std::array<PartialSwt, N> partial;
    std::array<uint8_t, 2 * N> raw;
    std::array<double, 2 * N> rho;
    BitVector v{size_t(2 * b.n), raw.data()};
    check(qbp_posterior_to_swt(&p, weights.data()) == QUANTUM_OK &&
              quantum_swt_to_partial(weights.data(), b.n, partial.data(), &v, rho.data()) == QUANTUM_OK,
          "CSS soft weights");
    for (int a = 0; a < 2; a++) {
        for (int i = 0; i < b.n; i++) {
            hard[a][i] = raw[a * b.n + i];
            rel[a][i] = rho[a * b.n + i];
        }
        auto &rows = b.axes[a].checks;
        for (size_t i = 0; i < rows.size(); i++) {
            check(y.data[rows[i]] <= 1, "nonbinary syndrome");
            s[a][i] = y.data[rows[i]];
        }
        for (const auto &v : b.axes[a].dependencies)
            check(!((v & s[a]).count() & 1), "inconsistent measured syndrome");
    }
}
double cost(const Entry &e, Score score)
{
    if (score == Score::Prior)
        return e.weight;
    if (score == Score::Tie)
        return e.weight + e.swt / (1.0 + e.swt);
    return score == Score::Mixed ? e.swt + 3 * e.weight : e.swt;
}
int winner(const List &l, int used, Score score)
{
    check(used > 0 && used <= l.count, "CSS prefix");
    int best = 0;
    for (int j = 1; j < used; j++)
        if (cost(l.items[j], score) < cost(l.items[best], score))
            best = j;
    return best;
}
void List::push(const Pair &v, const Input &in, int n, Score score)
{
    check(count < MaxL, "CSS trace capacity");
    double swt = 0;
    for (int i = 0; i < n; i++)
        swt += in.weights[i].w[pauli(v.x[i], v.z[i])];
    items[count] = {v, int((v.x | v.z).count()), swt};
    if (!count || cost(items[count], score) < cost(items[best], score))
        best = count;
    count++;
}

namespace
{
struct Key {
    double value;
    int index;
};
bool less(Key x, Key y) { return x.value < y.value || (x.value == y.value && x.index < y.index); }
// Bounded stable insertion, replaceable by a comparator network.
void insert(Key *keep, int &size, int cap, Key k, Stats &stats)
{
    int i = size;
    while (i > 0) {
        stats.comparisons++;
        if (!less(k, keep[i - 1]))
            break;
        if (i < cap)
            keep[i] = keep[i - 1];
        --i;
    }
    if (i < cap)
        keep[i] = k;
    if (size < cap)
        ++size;
}
struct Side {
    std::array<Bits, MaxL / 2> word;
    int anchor = 0;
};
void generate(const Bank &b, const Input &in, int a, const Config &c, Side &side, Stats &st)
{
    const auto &axis = b.axes[a];
    const auto &rel = in.rel[a];
    const auto &hard = in.hard[a];
    const int quota = c.limit / (2 * c.active);
    std::array<Key, MaxBases> bases;
    int count = 0;
    for (int i = 0; i < c.stored; i++) {
        double penalty = 0;
        if (c.select)
            for (int j : axis.bank[i].free)
                penalty += std::max(0., 4. - rel[j]);
        insert(bases.data(), count, c.active, {penalty, i}, st);
    }
    double best = 0;
    for (int t = 0; t < c.active; t++) {
        int id = bases[t].index;
        st.selected[a] |= 1u << id;
        const Basis &f = axis.bank[id];
        auto base = f.encode(in.s[a], hard);
        st.base_reads += int(in.s[a].count());
        for (int j : f.free)
            st.base_reads += hard[j];
        std::array<Key, 12> top;
        int q = 0;
        for (int j = 0; j < int(f.free.size()); j++)
            insert(top.data(), q, 12, {rel[f.free[j]], j}, st);
        // A constraint bit is a systematic pivot flip, determined uniquely by
        // the syndrome and the free mask. Inspect only delta coordinates.
        std::array<Key, 32> piv;
        int d = 0;
        Bits used;
        if (c.touched)
            for (auto v : top)
                used |= f.generator[v.index];
        if (c.delta)
            for (int j : f.pivot)
                if (!c.touched || used[j])
                    insert(piv.data(), d, c.delta, {-rel[j], j}, st);
        unsigned rhs = 0, proj[12] = {};
        for (int i = 0; i < d; i++) {
            int j = piv[i].index;
            if (base[j] != hard[j])
                rhs |= 1u << i;
            for (int v = 0; v < 12; v++)
                if (f.generator[top[v].index][j])
                    proj[v] |= 1u << i;
        }
        std::array<Key, MaxL / 2> keep;
        int size = 0;
        const int probes = c.order == Order::Orb || c.order == Order::Chase ? quota : c.probes;
        for (int i = 0; i < probes; i++) {
            unsigned mask = (c.order == Order::Chase || c.cube) ? unsigned(i) : b.patterns[i];
            unsigned diff = rhs;
            double value = 0;
            for (int j = 0; j < 12; j++)
                if (mask >> j & 1) {
                    diff ^= proj[j];
                    value += top[j].value;
                }
            for (int j = 0; j < d; j++)
                if (diff >> j & 1)
                    value -= piv[j].value;
            st.local_ones += diff != 0;
            if (c.order == Order::Hard)
                value = (diff ? 2. : 0.) + value / (1. + value);
            if (probes == quota)
                keep[size++] = {value, i};
            else
                insert(keep.data(), size, quota, {value, i}, st);
        }
        st.probes += probes;
        st.discarded += probes - quota;
        for (int i = 0; i < quota; i++) {
            int pos = i * c.active + t;
            unsigned mask =
                (c.order == Order::Chase || c.cube) ? unsigned(keep[i].index) : b.patterns[keep[i].index];
            Bits w = base;
            for (int j = 0; j < 12; j++)
                if (mask >> j & 1) {
                    int v = top[j].index;
                    w ^= f.generator[v];
                    ++st.flips;
                    st.xors += f.fanout[v];
                }
            side.word[pos] = w;
            double margin = c.anchor_bias * int(w.count());
            for (int j = 0; j < b.n; j++)
                if (w[j] != hard[j])
                    margin += rel[j];
            if ((!i && !t) || margin < best) {
                best = margin;
                side.anchor = pos;
            }
        }
    }
}
} // namespace
Input rank_input(const Bank &b, const QbpResult &post, const BitVector &s, const QbpWorkspace &bp,
                 const QbpPrior &prior, double previous)
{
    Input out(b, post, s);
    if (previous == 0)
        return out;
    check(previous > 0 && previous <= 1 && !post.quantization && post.iterations_used >= 2 &&
              bp.code == b.code && prior.length == post.length && prior.prior_x && prior.prior_y &&
              prior.prior_z && bp.post_x == post.post_x,
          "last-two APP requires a matching floating BP workspace");
    // The final iteration exits before variable_update. Sum of the previous
    // outgoing extrinsics is (degree-1)*APP_previous + channel.
    std::array<double, N> llr[3];
    for (int i = 0; i < b.n; i++) {
        auto *h = &b.code->graph.col_header[i];
        int degree = 0;
        double sum[] = {-prior.prior_x[i], -prior.prior_y[i], -prior.prior_z[i]};
        for (auto *e = h->down; e != h; e = e->down) {
            int j = e->edge_index;
            sum[0] += bp.v2c_x[j];
            sum[1] += bp.v2c_y[j];
            sum[2] += bp.v2c_z[j];
            ++degree;
        }
        check(degree >= 2, "APP history requires degree >=2");
        const double last[] = {post.post_x[i], post.post_y[i], post.post_z[i]};
        for (int j = 0; j < 3; j++)
            llr[j][i] = (1 - previous) * last[j] + previous * (sum[j] / (degree - 1));
    }
    auto blend = post;
    blend.post_x = llr[0].data();
    blend.post_y = llr[1].data();
    blend.post_z = llr[2].data();
    Input temp(b, blend, s);
    out.rel = temp.rel;
    out.hard = temp.hard;
    return out;
}

void search(const Bank &b, const Input &in, const Config &c, List &out)
{
    validate(b, c);
    out.stats = {};
    out.count = 0;
    out.best = -1;
    Side x, z;
    Config part = c;
    if (c.condition)
        part.limit /= 2;
    generate(b, in, 0, part, x, out.stats);
    generate(b, in, 1, part, z, out.stats);
    if (c.condition) {
        // Bias each branch with the opposite provisional anchor. No new BP pass.
        Input next = in;
        for (int a = 0; a < 2; a++) {
            auto &other = a == 0 ? z.word[z.anchor] : x.word[x.anchor];
            for (int i = 0; i < b.n; i++) {
                auto *w = in.weights[i].w;
                double llr = a == 0 ? w[pauli(true, other[i])] - w[pauli(false, other[i])]
                                    : w[pauli(other[i], true)] - w[pauli(other[i], false)];
                next.hard[a][i] = llr < 0;
                next.rel[a][i] = std::abs(llr);
            }
            Side extra;
            generate(b, next, a, part, extra, out.stats);
            auto &all = a == 0 ? x : z;
            std::copy_n(extra.word.begin(), part.limit / 2, all.word.begin() + part.limit / 2);
        }
    }
    if (c.diagonal) {
        for (int j = 0; j < c.limit / 2; j++) {
            out.push({x.word[j], z.word[j]}, in, b.n, c.score);
            out.push({x.word[j], z.word[(j + 1) % (c.limit / 2)]}, in, b.n, c.score);
        }
        return;
    }
    std::swap(x.word[0], x.word[x.anchor]);
    std::swap(z.word[0], z.word[z.anchor]);
    if (c.bound_blocks) {
        // With a fixed opposite anchor each block contributes at least
        // max(|x_block|,|z_block|) to physical weight. Strict improvements
        // only. All comparisons in a batch see the same previous incumbent.
        std::array<Bits, 8> block;
        for (int i = 0; i < b.n; i++)
            block[i * c.bound_blocks / b.n][i] = true;
        int anchor[2][8] = {};
        for (int i = 0; i < c.bound_blocks; i++) {
            anchor[0][i] = int((x.word[0] & block[i]).count());
            anchor[1][i] = int((z.word[0] & block[i]).count());
        }
        int threshold = b.n + 1;
        for (int j = 0; j < c.limit; j++) {
            if (j && j % 16 == 0)
                threshold = out.items[out.best].weight;
            int ix = j == 1 ? 1 : (j % 2 ? 0 : j / 2), iz = j == 1 ? 1 : (j % 2 ? j / 2 : 0);
            if (j >= 16) {
                int lower = 0;
                const auto &varied = ix ? x.word[ix] : z.word[iz];
                for (int i = 0; i < c.bound_blocks; i++)
                    lower += std::max(int((varied & block[i]).count()), anchor[ix ? 1 : 0][i]);
                if (lower >= threshold)
                    continue;
            }
            out.push({x.word[ix], z.word[iz]}, in, b.n, c.score);
            out.stats.last_batch = 1 + j / 16;
        }
        return;
    }
    out.push({x.word[0], z.word[0]}, in, b.n, c.score);
    out.push({x.word[1], z.word[1]}, in, b.n, c.score);
    for (int j = 1; j < c.limit / 2; j++) {
        out.push({x.word[j], z.word[0]}, in, b.n, c.score);
        out.push({x.word[0], z.word[j]}, in, b.n, c.score);
        if (c.stop >= 0 && out.count % 16 == 0 && out.items[out.best].swt <= c.stop)
            break;
    }
}
Result decode(const Bank &b, QbpWorkspace &bp, const QbpConfig &cfg, const QbpPrior &prior,
              const BitVector &s, const Config &c, List &work)
{
    validate(b, c);
    check(bp.code == b.code && !cfg.fixed_iterations && cfg.max_iterations, "bounded BP only");
    QbpResult p{};
    check(qbp_decode(&bp, &cfg, &prior, &s, &p) == QUANTUM_OK, "CSS BP");
    work.count = 0;
    work.best = -1;
    work.stats = {};
    if (p.syndrome_matched)
        return {b.pack(p.hard_estimate), int(p.iterations_used), 0};
    check(p.iterations_used == cfg.max_iterations, "BP iterations");
    search(b, rank_input(b, p, s, bp, prior, c.history), c, work);
    return {work.items[work.best].word, int(p.iterations_used), work.count};
}
} // namespace css
