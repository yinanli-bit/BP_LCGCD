#include "bplcgcd/multi_gcd.hpp"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <cmath>
namespace multi
{
namespace
{
void check(bool test, const char *msg)
{
    if (!test)
        throw std::invalid_argument(msg);
}
// One interleaved, punctured affine RM pattern per target free set.
// First f entries define its requested positions. Rank repair is offline.
std::array<int, N> indicator(int n, int f, int id)
{
    int size = 1;
    while (size < n)
        size *= 2;
    std::array<int, 2 * N> address;
    std::iota(address.begin(), address.begin() + size, 0);
    unsigned state = 0x6812ac83u;
    for (int j = size - 1; j > 0; j--) {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        std::swap(address[j], address[state % (j + 1)]);
    }
    std::vector<std::pair<int, int>> keys;
    for (int j = 0; j < n; j++) {
        int bit = int(std::bitset<16>(address[j] & (1 + id / 2)).count() % 2) ^ (id & 1);
        keys.emplace_back(bit * size + address[j], j);
    }
    std::sort(keys.begin(), keys.end());
    std::array<int, N> desired{};
    for (int j = 0; j < f; j++)
        desired[keys[j].second] = 1;
    return desired;
}
// Offline only. Rows of [I P | T] use physical column labels. A pivot
// exchange adds one row to every other row incident on the new pivot.
void shorten(Basis &f, int n, const std::array<int, N> &load, int balance)
{
    using Row = std::bitset<2 * N>;
    int r = int(f.pivot.size()), k = int(f.free.size()), m = int(f.transform.size());
    std::vector<Row> rows(r);
    for (int i = 0; i < r; i++) {
        int j = f.pivot[i];
        rows[i][j] = true;
        for (int v = 0; v < k; v++)
            rows[i][f.free[v]] = f.generator[v][j];
        for (int v = 0; v < m; v++)
            rows[i][n + v] = f.transform[v][j];
    }
    for (int pass = 0; pass < 3; pass++) {
        bool moved = false;
        for (int v = 0; v < k; v++) {
            int j = f.free[v], cost = 0, pick = -1;
            std::array<int, N> ids;
            int size = 0;
            for (int i = 0; i < r; i++)
                if (rows[i][j])
                    ids[size++] = i;
            for (int h = 0; h < size; h++) {
                int i = ids[h];
                int change = balance * (load[j] - load[f.pivot[i]]);
                if (balance == 512 && change >= 0)
                    continue;
                if (balance == -1) {
                    if (size < 8)
                        continue;
                    change = (load[j] - load[f.pivot[i]]) * 4 + 16;
                }
                int w = int(rows[i].count());
                for (int l = 0; l < size; l++)
                    if (h != l)
                        change += w - 2 * int((rows[i] & rows[ids[l]]).count());
                if (change < cost) {
                    cost = change;
                    pick = i;
                }
            }
            if (pick < 0)
                continue;
            for (int i = 0; i < r; i++)
                if (i != pick && rows[i][j])
                    rows[i] ^= rows[pick];
            std::swap(f.pivot[pick], f.free[v]);
            moved = true;
        }
        if (!moved)
            break;
    }
    for (auto &x : f.transform)
        x.reset();
    for (int v = 0; v < k; v++) {
        auto &g = f.generator[v];
        g.reset();
        g[f.free[v]] = true;
        for (int i = 0; i < r; i++)
            g[f.pivot[i]] = rows[i][f.free[v]];
        f.fanout[v] = int(g.count()) - 1;
    }
    for (int v = 0; v < m; v++)
        for (int i = 0; i < r; i++)
            f.transform[v][f.pivot[i]] = rows[i][n + v];
}
} // namespace
Codebook::Codebook(const Bank &b, Design kind) : base(b)
{
    for (int a = 0; a < 2; a++) {
        std::array<int, N> load{};
        bank[a] = b.axes[a].bank;
        index[a].resize(bank[a].size());
        for (int i = 0; i < int(bank[a].size()); i++) {
            auto &f = bank[a][i];
            if (kind == Design::Reed)
                shorten(f, b.n, indicator(b.n, int(f.free.size()), i), 512);
            else if (kind != Design::Random && !(kind == Design::Hybrid && i % 2))
                shorten(f, b.n, load,
                        kind == Design::Short        ? 0
                        : kind == Design::Complement ? 512
                        : kind == Design::Clip       ? -1
                                                     : 4);
            for (int j : f.pivot)
                load[j]++;
            index[a][i].fill(-1);
            for (int j = 0; j < int(f.free.size()); j++)
                index[a][i][f.free[j]] = j;
        }
    }
    // ORB order over the remaining nine coordinates. Include weight five
    // only beyond the weight-four pool, to support a full 256-tail schedule.
    std::vector<std::pair<int, unsigned>> order;
    for (unsigned m = 0; m < 512; m++) {
        int key = std::bitset<9>(m).count() > 4 ? 100 : 0;
        for (int j = 0; j < 9; j++)
            if (m >> j & 1)
                key += j + 1;
        order.emplace_back(key, m << 3);
    }
    std::sort(order.begin(), order.end());
    for (int i = 0; i < 256; i++)
        tails[i] = order[i].second;
}
namespace
{
struct Key {
    double cost;
    unsigned id;
};
bool less(Key a, Key b)
{
    return a.cost < b.cost || (a.cost == b.cost && a.id < b.id);
}
void keep(Key *k, int size, int cap, Key v, int &cmp)
{
    int i = std::min(size, cap);
    while (i) {
        cmp++;
        if (!less(v, k[i - 1]))
            break;
        if (i < cap)
            k[i] = k[i - 1];
        i--;
    }
    if (i < cap)
        k[i] = v;
}
struct Side {
    std::array<Bits, 128> words;
    int anchor = 0;
};
// Three-bit min-plus distance transform. At step j both endpoints
// read the previous layer. Stable ties use the numeric head mask.
void lookup(const unsigned *col, const double *rho, const double *weights, Key *table, Work &s)
{
    for (int h = 0; h < 8; h++)
        table[h] = {INFINITY, 8};
    for (unsigned h = 0; h < 8; h++) {
        unsigned addr = 0;
        double cost = 0;
        for (int j = 0; j < 3; j++)
            if (h >> j & 1) {
                addr ^= col[j];
                cost += rho[j];
            }
        keep(table + (addr & 7), 1, 1, {cost, h}, s.head_cmp);
        s.head++;
    }
    for (int bit = 1, j = 0; j < 3; j++, bit *= 2)
        for (int i = 0; i < 8; i++)
            if (!(i & bit)) {
                auto l = table[i], r = table[i | bit];
                l.cost += weights[j];
                r.cost += weights[j];
                if (less(l, table[i | bit]))
                    table[i | bit] = l;
                if (less(r, table[i]))
                    table[i] = r;
                s.head_cmp += 2;
            }
}
void generate(const Codebook &b, const Input &in, const Plan &p, int a, Side &side, Work &s)
{
    const auto &hard = in.hard[a];
    const auto &rho = in.rel[a];
    const auto &axis = b.base.axes[a];
    int n = b.base.n, quota = p.limit / (2 * p.active);
    std::array<int, N> order;
    std::iota(order.begin(), order.begin() + n, 0);
    // Bounded shared merge order, without library sort fallback.
    std::array<int, N> next;
    auto before = [&](int i, int j) {
        s.rank_cmp++;
        return rho[i] < rho[j] || (rho[i] == rho[j] && i < j);
    };
    for (int step = 1; step < n; step *= 2) {
        for (int l = 0; l < n; l += 2 * step) {
            int left = l, mid = std::min(l + step, n), right = mid, end = std::min(l + step * 2, n);
            for (int i = l; i < end; i++) {
                bool take = right == end || (left < mid && before(order[left], order[right]));
                next[i] = take ? order[left++] : order[right++];
            }
        }
        std::copy_n(next.begin(), n, order.begin());
    }
    Bits residual = in.s[a], cover;
    for (int i = 0; i < int(axis.H.size()); i++)
        residual[i] = residual[i] ^ ((axis.H[i] & hard).count() & 1);
    for (int i = 0; i < int(b.bank[a][0].pivot.size()); i++)
        cover[order[i]] = true;
    // Common particular solution. All other T matrices can be omitted.
    Bits shared = b.bank[a][0].encode(residual, {});
    s.shared += int(residual.count());
    Key chosen[16];
    for (int i = 0; i < p.stored; i++) {
        auto &f = b.bank[a][i];
        double score = p.select == Rule::Minimum ? -INFINITY : 0;
        for (int j : f.free) {
            switch (p.select) {
            case Rule::Risk:
                score += std::max(0., 4 - rho[j]);
                break;
            case Rule::Sum:
                score -= rho[j];
                break;
            case Rule::Minimum:
                score = std::max(score, -rho[j]);
                break;
            case Rule::Coverage:
                score += cover[j];
                break;
            case Rule::Fixed:
                break;
            case Rule::Residual:
                score += std::max(0., 4 - rho[j]) + 2 * shared[j];
                break;
            }
        }
        keep(chosen, i, p.active, {score, unsigned(i)}, s.base_cmp);
    }
    double anchor = 0;
    for (int t = 0; t < p.active; t++) {
        auto id = chosen[t].id;
        s.selected[a] |= 1u << id;
        const auto &f = b.bank[a][id];
        auto &map = b.index[a][id];
        Bits base = hard ^ shared;
        for (int j : f.free)
            if (shared[j]) {
                base ^= f.generator[map[j]];
                s.reads++;
            }
        int fv[12], q = 0;
        double fr[12];
        Bits used;
        for (int i = 0; q < 12; i++) {
            int j = order[i];
            s.columns++;
            if (map[j] < 0)
                continue;
            fv[q] = map[j];
            fr[q] = rho[j];
            used |= f.generator[fv[q++]];
        }
        unsigned rhs = 0, col[12] = {};
        double weights[32] = {};
        int d = 0;
        for (int i = n - 1; i >= 0 && d < p.delta; i--) {
            int j = order[i];
            s.rows++;
            if (map[j] >= 0 || ((p.touched || p.mode == Mode::Join) && !used[j]))
                continue;
            if (hard[j] != base[j])
                rhs |= 1u << d;
            for (int k = 0; k < 12; k++)
                if (f.generator[fv[k]][j])
                    col[k] |= 1u << d;
            weights[d++] = rho[j];
        }
        s.active_bits += d;
        Key table[8];
        if (p.steer) {
            // Prefer equations affected by a head bit. At most three swaps.
            unsigned effect = col[0] | col[1] | col[2];
            int h = 0;
            for (int j = 0; j < d && h < 3; j++)
                if (effect >> j & 1) {
                    auto exchange = [&](unsigned &m) {
                        if (((m >> j) ^ (m >> h)) & 1)
                            m ^= (1u << j) | (1u << h);
                    };
                    exchange(rhs);
                    for (auto &v : col)
                        exchange(v);
                    std::swap(weights[h], weights[j]);
                    h++;
                }
        }
        if (p.mode == Mode::Join)
            lookup(col, fr, weights, table, s);
        Key list[128];
        unsigned masks[256], diffs[256];
        for (int i = 0; i < p.probes; i++) {
            unsigned mask = b.base.patterns[i], diff = rhs;
            if (p.mode == Mode::Join) {
                mask = b.tails[i];
                for (int j = 3; j < 12; j++)
                    if (mask >> j & 1)
                        diff ^= col[j];
                mask |= table[diff & 7].id;
            }
            double value = 0;
            for (int j = 0; j < 12; j++)
                if (mask >> j & 1) {
                    value += fr[j];
                    if (p.mode != Mode::Join || j < 3)
                        diff ^= col[j];
                    s.projection++;
                }
            for (int j = 0; j < d; j++)
                if (diff >> j & 1) {
                    value += weights[j];
                    s.added++;
                }
            s.nonzero += diff != 0;
            masks[i] = mask;
            diffs[i] = diff;
            if (p.mode == Mode::Direct)
                list[i] = {value, unsigned(i)};
            else {
                int cap = quota / p.groups;
                keep(list + (i % p.groups) * cap, i / p.groups, cap, {value, unsigned(i)}, s.local_cmp);
            }
        }
        s.local += p.probes;
        for (int i = 0; i < quota; i++) {
            int pos = i * p.active + t;
            unsigned k = list[(i % p.groups) * (quota / p.groups) + i / p.groups].id;
            s.kept_nonzero += diffs[k] != 0;
            Bits w = base;
            for (int j = 0; j < 12; j++)
                if (masks[k] >> j & 1) {
                    w ^= f.generator[fv[j]];
                    s.xors += f.fanout[fv[j]];
                    s.flips++;
                }
            side.words[pos] = w;
            double loss = p.bias * int(w.count());
            for (int j = 0; j < n; j++)
                if (w[j] != hard[j])
                    loss += rho[j];
            if (!pos || loss < anchor) {
                anchor = loss;
                side.anchor = pos;
            }
        }
    }
    std::swap(side.words[0], side.words[side.anchor]);
}
void validate(const Codebook &b, const Plan &p)
{
    check(p.active >= 1 && p.stored >= p.active && p.stored <= int(b.bank[0].size()) && p.limit >= 4 &&
              p.limit <= 256 && p.limit % (2 * p.active) == 0 && p.probes >= p.limit / (2 * p.active) &&
              p.probes <= 256 && p.delta >= 0 && p.delta <= 32 &&
              (p.mode != Mode::Direct || (p.probes == p.limit / (2 * p.active) && !p.delta)) &&
              (p.mode != Mode::Join || p.delta >= 3) && p.groups >= 1 &&
              (p.limit / (2 * p.active)) % p.groups == 0 && (p.mode != Mode::Direct || p.groups == 1) &&
              p.feedback >= 0 && p.feedback <= 3 && p.bias >= 0 && p.bias <= 16 &&
              (!p.steer || p.mode == Mode::Join) && (p.feedback != 2 || p.active % 2 == 0),
          "P3 schedule");
}
} // namespace
void search(const Codebook &b, const Input &in, const Plan &p, Output &o)
{
    validate(b, p);
    o.work = {};
    auto &l = o.list;
    l.stats = {};
    l.count = 0;
    l.best = -1;
    Side x, z;
    if (!p.feedback) {
        generate(b, in, p, 0, x, o.work);
        generate(b, in, p, 1, z, o.work);
    } else {
        Plan part = p;
        if (p.feedback == 2) {
            part.active /= 2;
            part.limit /= 2;
            generate(b, in, part, 0, x, o.work);
            generate(b, in, part, 1, z, o.work);
        }
        Input update = in;
        for (int a = 0; a < 2; a++) {
            const Bits &other = p.feedback == 2 ? (a ? x.words[0] : z.words[0]) : in.hard[1 - a];
            if (p.feedback == 1) {
                bool valid = true;
                auto &h = b.base.axes[1 - a].H;
                for (int j = 0; j < int(h.size()); j++)
                    if (((other & h[j]).count() & 1) != in.s[1 - a][j])
                        valid = false;
                if (!valid)
                    continue;
            }
            for (int j = 0; j < b.base.n; j++) {
                auto &w = in.weights[j].w;
                double d = other[j] ? w[PAULI_Y] - w[a ? PAULI_X : PAULI_Z]
                                    : w[a ? PAULI_Z : PAULI_X] - w[PAULI_I];
                update.hard[a][j] = d < 0;
                update.rel[a][j] = std::abs(d);
            }
        }
        if (p.feedback == 2) {
            for (int a = 0; a < 2; a++) {
                Side extra;
                generate(b, update, part, a, extra, o.work);
                auto &side = a ? z : x;
                std::copy_n(extra.words.begin(), p.limit / 4, side.words.begin() + p.limit / 4);
            }
        } else {
            generate(b, update, p, 0, x, o.work);
            generate(b, update, p, 1, z, o.work);
        }
    }
    auto emit = [&](int i, int j) {
        auto &u = x.words[i], &v = z.words[j];
        int w = int((u | v).count());
        if (!l.count || w < l.items[l.best].weight)
            l.best = l.count;
        l.items[l.count++] = {{u, v}, w, 0};
        return w;
    };
    int ix = 0, iz = 0, wx = emit(0, 0), wz = wx;
    if (!p.cross)
        emit(1, 1);
    for (int i = 1; i < p.limit / 2; i++) {
        if (p.gate && x.words[i] == x.words[0])
            o.work.skipped++;
        else if (int w = emit(i, 0); w < wx) {
            ix = i;
            wx = w;
        }
        if (p.gate && z.words[i] == z.words[0])
            o.work.skipped++;
        else if (int w = emit(0, i); w < wz) {
            iz = i;
            wz = w;
        }
    }
    if (p.cross)
        emit(ix, iz);
}
Result decode(const Codebook &b, QbpWorkspace &bp, const QbpConfig &cfg, const QbpPrior &prior,
              const BitVector &s, const Plan &p, Output &o)
{
    validate(b, p);
    check(bp.code == b.base.code && !cfg.fixed_iterations && cfg.max_iterations, "bounded QNMS");
    QbpResult post{};
    check(qbp_decode(&bp, &cfg, &prior, &s, &post) == QUANTUM_OK, "QNMS");
    if (post.syndrome_matched) {
        o.work = {};
        o.list.stats = {};
        o.list.count = 0;
        o.list.best = -1;
        return {b.base.pack(post.hard_estimate), int(post.iterations_used), 0};
    }
    check(post.iterations_used == cfg.max_iterations, "iteration cap");
    search(b, Input(b.base, post, s), p, o);
    return {o.list.items[o.list.best].word, int(post.iterations_used), o.list.count};
}
} // namespace multi
