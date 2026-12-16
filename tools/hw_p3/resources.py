"""Matrix and routing tradeoffs. Logic stages are a schedule model, not measured clocks."""

import argparse
import csv
import io
import math
import statistics
from itertools import combinations
from pathlib import Path
from run import ALL, BUILD, ROOT, execute
from summary import save

DESIGNS = ["Random", "Short", "Balanced", "Hybrid", "Complement", "Clip", "RM"]


def dimensions(build, c):
    audit = execute(build, "-", "", c, 10, 1, 0, 0, False)
    items = {}
    for row in csv.reader(io.StringIO(audit.stdout.decode())):
        d, a, i, n, r, m, p, t, fan, tfan = map(int, row[:-1])
        mask = int(row[-1], 2)
        assert mask.bit_count() == r
        items[d, a, i] = (p, t, fan, tfan, mask)
    assert len(items) == 7 * 2 * 16
    return n, r, m, items


def h(n):
    return (n - 1).bit_length()


def depth(n):
    return h(n) * (h(n) + 1) // 2


def net(n):
    return depth(n) * (1 << h(n)) // 2


def schedule(code, n, r, m, label, design, M, U, lanes, cores):
    # Fully pipelined comparator arrays for one batch. Batch dependency
    # is charged serially. X, Z in parallel. No inter-bank overlap.
    f = n - r
    core = label == "CorePW"
    join = label[0] in "CBR" and not label.startswith(("BP", "CP")) and not core
    full = core or label == "Shared" or label.endswith("Full")
    limit = 64 if label.endswith("short") else 128
    quota = limit // 16
    rank_depth = max(depth(f), depth(r)) if core else depth(n)
    rank_units = (net(f) + net(r)) * cores * 2 if core else 2 * net(n)
    pick = 1 + h(f) + depth(M)
    load = h(M)
    # Prefix sum + scatter, twice if the selected pivots depend on the free columns.
    compact = 0 if core else (1 if label == "Shared" else 2) * (2 * h(n) + h(n))
    init = h(f + m) if core else h(6) + h(m) + h(f) + 2
    # Head-influenced equation permutation, eight-way collision minima
    # and three add/compare stages, followed by addressed lookup per tail.
    table = 3 * h(12) + 2 + 3 + 6 if join else 0
    maxw = 4 if not join else (6 if U <= 32 else 7)
    pattern = h(maxw + 1) + h(12 + maxw) + (4 if join else 0)
    choose = depth(lanes + quota) if full else h(lanes // quota) + 1
    select_cu = net(lanes + quota) if full else lanes
    batches = math.ceil(U / lanes)
    first = max(rank_depth, pick) if not core else pick
    setup = load + max(init, rank_depth if core else compact) + table
    last = h(maxw + 1) + h(n) + h(limit // 2) + 1 + (limit // 16) * (1 + h(n) + h(16) + 1)
    passes = math.ceil(8 / cores)
    levels = first + passes * (setup + batches * (pattern + choose)) + last
    return dict(
        code=code,
        method=label,
        bank=DESIGNS[design],
        M=M,
        A=8,
        U=U,
        L=limit,
        lanes=lanes,
        bases_per_axis=cores,
        batches=batches,
        passes=passes,
        levels=levels,
        rank_units=rank_units,
        rank_depth=rank_depth,
        local_units=2 * cores * select_cu,
        table_units=2 * cores * 80 if join else 0,
        basis_units=2 * net(M),
        join_states=2 * cores * 8 if join else 0,
        proj_bits=2 * cores * 12 * 12,
        template_bits=U * (9 if join else 12),
        cache_bits=2 * cores * 12 * r,
        list_bits=limit * n,
        route_flags=0 if core else 4 * cores * n,
        compact_stages=compact,
        table_stages=table,
        score_width=16,
        worst_local=16 * U,
        worst_columns=16 * 12 + (16 * (f + m) if core else 2 * m + 16 * min(f, r)),
        max_flip=maxw,
        worst_p_xor=limit * maxw * r,
    )


def run(build, dest):
    banks = []
    hw = []
    for code in ALL:
        n, r, m, data = dimensions(build, code)
        f = n - r
        for i, label in enumerate(DESIGNS):
            for M in [1, 2, 4, 8, 12, 16]:
                both = [data[i, a, j] for a in range(2) for j in range(M)]
                distances = []
                imbalance = []
                for a in range(2):
                    masks = [data[i, a, j][4] for j in range(M)]
                    distances.extend((x ^ y).bit_count() for x, y in combinations(masks, 2))
                    imbalance.append(statistics.pstdev(sum((x >> j) & 1 for x in masks) for j in range(n)))
                pp = sum(x[0] for x in both)
                tt = sum(x[1] for x in both)
                t0 = sum(data[i, a, 0][1] for a in range(2))
                banks.append(
                    dict(
                        code=code,
                        n=n,
                        r=r,
                        m=m,
                        bank=label,
                        M=M,
                        ones_P=pp,
                        ones_T=tt,
                        ones_T0=t0,
                        density_P=pp / (2 * M * r * f),
                        density_T=tt / (2 * M * r * m),
                        mean_fan=pp / (2 * M * f),
                        max_fan=max(x[2] for x in both),
                        max_T_fan=max(x[3] for x in both),
                        mean_distance=statistics.mean(distances) if distances else "",
                        min_distance=min(distances) if distances else "",
                        load_sd=statistics.mean(imbalance),
                        full_bits=2 * M * r * (f + m),
                        shared_bits=2 * r * (M * f + m),
                        mask_bits=2 * M * n,
                        sparse_bits=(pp + t0) * h(r) + (2 * M * f + 2 * m + 2) * h(pp + t0 + 1),
                    )
                )
        for name, d, M, U in [
            ("CorePW", 0, 16, 256),
            ("Shared", 0, 16, 256),
            ("R64", 0, 16, 64),
            ("C64", 4, 16, 64),
            ("C32", 4, 16, 32),
            ("C8", 4, 8, 64),
            ("CFull", 4, 16, 64),
            ("CP96", 4, 16, 96),
            ("B64", 2, 16, 64),
            ("B128", 2, 16, 128),
            ("BFull", 2, 16, 128),
            ("BP160", 2, 16, 160),
            ("B8", 2, 8, 128),
            ("CP32", 4, 16, 32),
            ("CP64", 4, 16, 64),
            ("BP96", 2, 16, 96),
            ("BP128", 2, 16, 128),
            ("Cshort", 4, 16, 64),
            ("Bshort", 2, 16, 128),
        ]:
            for lanes in (8, 16, 32):
                for cores in (2, 4, 8):
                    hw.append(schedule(code, n, r, m, name, d, M, U, lanes, cores))
    save(dest / "banks.csv", banks)
    save(dest / "hardware.csv", hw)
    obs = [r for r in csv.DictReader((dest / "work.csv").open()) if r["stage"] == "paper"]
    coverage = []
    for row in obs:
        if not row["method"].startswith("RndM") or not row["method"][4:].isdigit():
            continue
        code = row["code"]
        M = int(row["method"][4:])
        b = next(x for x in banks if x["code"] == code)
        n = b["n"]
        f = n - b["r"]
        F = 0
        expectation = 0
        for i in range(f):
            F += math.comb(f, i) * math.comb(n - f, f - i) / math.comb(n, f)
            expectation += 1 - F**M
        coverage.append(
            dict(
                code=code,
                M=M,
                n=n,
                f=f,
                ideal=expectation,
                observed=row["maxcover"],
                chosen=row["chosen_cover"],
            )
        )
    save(dest / "coverage.csv", coverage)

    # Empirical front at a common engine count. No claim of significance.
    def rows(file):
        with (dest / file).open() as fp:
            return {(r["code"], r["method"]): r for r in csv.DictReader(fp) if r["stage"] == "cost"}

    scores, work = rows("summary.csv"), rows("work.csv")
    table = []
    for hwrow in hw:
        if (hwrow["lanes"], hwrow["bases_per_axis"]) != (16, 4):
            continue
        pair = hwrow["code"], hwrow["method"]
        if pair not in scores:
            continue
        r = scores[pair]
        bank = next(
            b for b in banks if b["M"] == hwrow["M"] and b["code"] == pair[0] and b["bank"] == hwrow["bank"]
        )
        size = bank["full_bits" if pair[1] == "CorePW" else "shared_bits"]
        units = sum(hwrow[k] for k in ("rank_units", "local_units", "table_units", "basis_units"))
        table.append(
            dict(
                code=pair[0],
                method=pair[1],
                frames=r["frames"],
                errors=int(r["errors"]),
                ler=float(r["ler"]),
                L=hwrow["L"],
                levels=hwrow["levels"],
                matrix_bits=size,
                comparators=units,
                probes=hwrow["worst_local"],
                xors=float(work[pair]["xors"]),
            )
        )
    assert len(table) == len(scores) - len(set(k[0] for k in scores))
    for t in table:
        for k, columns in [
            ("front_2d", ("errors", "levels")),
            ("front_multi", ("errors", "levels", "matrix_bits", "comparators", "probes", "xors", "L")),
        ]:
            t[k] = int(
                not any(
                    x["code"] == t["code"]
                    and all(x[j] <= t[j] for j in columns)
                    and any(x[j] < t[j] for j in columns)
                    for x in table
                )
            )
    save(dest / "pareto.csv", table)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT)
    ap.add_argument("--build", type=Path, default=BUILD)
    a = ap.parse_args()
    run(a.build, a.out)
