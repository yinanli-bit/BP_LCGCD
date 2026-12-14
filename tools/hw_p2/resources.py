"""Structural storage and illustrative scheduling model, no RTL timing claims."""

import argparse
import hashlib
import json
import math
from run import codes, Path
from summarize import write


def depth(n):
    return (n - 1).bit_length()


def matrix(d, x, z):
    hx, hz = codes.surface_code(d)
    n = hx.cols
    rows = [a << n for a in hx.rows] + hz.rows
    r = len(rows)
    pivots = [i for i in range(d * d) if i % d != x] + [n + i for i in range(d * d) if i // d != z]
    free = sorted(set(range(2 * n)) - set(pivots))
    # Independent Python inversion, with the right-hand side carried explicitly.
    t = [1 << i for i in range(r)]
    original = rows.copy()
    for j, c in enumerate(pivots):
        pivot = next(i for i in range(j, r) if rows[i] >> c & 1)
        rows[j], rows[pivot] = rows[pivot], rows[j]
        t[j], t[pivot] = t[pivot], t[j]
        for i in range(r):
            if i != j and rows[i] >> c & 1:
                rows[i] ^= rows[j]
                t[i] ^= t[j]
    for j, row in enumerate(rows):
        assert all((row >> c & 1) == (i == j) for i, c in enumerate(pivots))
        lifted = 0
        for i in codes.set_bits(t[j]):
            lifted ^= original[i]
        assert lifted == row
    p = [sum(((row >> c) & 1) << i for i, c in enumerate(free)) for row in rows]
    payload = json.dumps([pivots, free, p, t], separators=(",", ":")).encode()
    pw = sum(v.bit_count() for v in p)
    tw = sum(v.bit_count() for v in t)
    return dict(
        x=x,
        z=z,
        p_ones=pw,
        t_ones=tw,
        p_density=pw / (r * len(free)),
        t_density=tw / r**2,
        row_max=max(u.bit_count() + v.bit_count() for u, v in zip(t, p)),
        base_xor=pw + tw - r,
        sha256=hashlib.sha256(payload).hexdigest(),
    )


def logic(d):
    # Fully replicated straight and block-detour votes. Do not share subexpressions.
    reductions = 0
    paths = 0
    for b in [0] if d == 5 else [0, 2, 3, 4]:
        for c in range(d):
            for i in range(0, d, b or d):
                end = min(d, i + (b or d))
                length = end - i
                paths += 1
                reductions += length - 1
                if b:
                    alternatives = (c > 0) + (c + 1 < d)
                    paths += alternatives
                    reductions += alternatives * (length + int(i > 0) + int(end < d))
            reductions += math.ceil(d / (b or d)) - 1
    return 2 * paths, 2 * reductions


def build(root):
    forms = []
    rows = []
    for d in (5, 7, 9, 11, 13):
        n = d * d + (d - 1) ** 2
        k = n + 1
        r = n - 1
        cuts = [d // 2, d // 4, 3 * d // 4, 0]
        bank = [matrix(d, cuts[i % 4], cuts[(i % 4 + i // 4) % 4]) for i in range(16)]
        assert len(set(a["sha256"] for a in bank)) == 16
        forms.extend(dict(d=d, index=j, **a) for j, a in enumerate(bank))
        for method, q, limit, h, stored, voting in [
            ("ORB", 16, 128, 4, 1, False),
            ("sLWO", 16, 128, 4, 1, False),
            ("Chase", 16, 128, 2, 1, False),
            ("Four", 0, 4, 2, 1, True),
            ("Cover", 16, 128, 4, 1, True),
            *[("ORB", 16, 128, 4, m, False) for m in (4, 8, 16)],
            *[("Four", 0, 4, 2, m, True) for m in (4, 8, 16)],
        ]:
            for lanes in (1, 4, 8):
                log = depth(k) if q else 0
                sort = log * (log + 1) // 2
                select = depth(d) + 1 + depth(stored) + 1 if stored > 1 else 0
                lift = depth(max(m["row_max"] for m in bank[:stored]))
                # Quantization, local minimum, branch select, stripe combine, vote reduction.
                vote = 1 + depth(6) + 2 + depth(d) + depth(4 * d) + 1 if voting else 0
                prefix = max(select + max(sort, lift), vote)
                width = min(lanes, limit)
                pipe = 1 + depth(h + 1) + 1 + depth(n) + depth(width) + 1
                rows.append(
                    dict(
                        d=d,
                        n=n,
                        method=method,
                        M=stored,
                        searched=1,
                        L=limit,
                        lanes=lanes,
                        top_q=q,
                        lut_bits=q * (limit - 4 if method == "Cover" else limit),
                        pt_bits=stored * r * (k + r),
                        map_bits=stored * 2 * n * depth(2 * n),
                        one_base_xor_max=max(m["base_xor"] for m in bank[:stored]),
                        sort_compare=(1 << log) * sort // 2,
                        sort_depth=sort,
                        select_depth=select,
                        selector_reductions=(8 * (d - 1) + 2 * stored - 1) if stored > 1 else 0,
                        vote_paths=logic(d)[0] if voting else 0,
                        vote_min_compare=logic(d)[1] if voting else 0,
                        vote_depth=vote,
                        matrix_depth=lift,
                        max_column_reads=h * width if q else 0,
                        batches=math.ceil(limit / lanes),
                        score_lanes=width,
                        pipe_depth=pipe,
                        post_cycles=prefix + pipe + math.ceil(limit / lanes) - 1,
                    )
                )
    write(root / "matrices.csv", forms)
    write(root / "hardware.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    build(parser.parse_args().root)
