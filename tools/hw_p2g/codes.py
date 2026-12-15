"""Build the seven CSS test instances, logical pairs and deterministic distance checks."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import generate_qldpc as q

CODES = ("u5", "u7", "u9", "r5", "r7", "r9", "gross")


def rotated(d):
    # Checkerboard of full faces with alternating weight-two truncated faces.
    x, z = [], []
    for i in range(-1, d):
        for j in range(-1, d):
            row = sum(
                1 << (a * d + b) for a in (i, i + 1) for b in (j, j + 1) if 0 <= a < d and 0 <= b < d
            )
            xc = (i + j) % 2 == 0
            if row.bit_count() == 4 or (row.bit_count() == 2 and (i in (-1, d - 1)) == xc):
                (x if xc else z).append(row)
    return q.Matrix(x, d * d), q.Matrix(z, d * d)


def gross():
    # x,y translate the first and second coordinate in Z_12 x Z_6.
    def block(terms):
        return q.Matrix(
            [
                sum(1 << (6 * ((i - a) % 12) + (j - b) % 6) for a, b in terms)
                for i in range(12)
                for j in range(6)
            ],
            72,
        )

    a = block([(3, 0), (0, 1), (0, 2)])
    b = block([(0, 3), (1, 0), (2, 0)])
    return q.hstack(a, b), q.hstack(q.transpose(b), q.transpose(a))


def build(code):
    if code == "gross":
        return gross()
    if code not in CODES and code != "r3":
        raise ValueError(code)
    return (q.surface_code if code[0] == "u" else rotated)(int(code[1:]))


def quotient(check, stabilizer):
    # Independent null vectors modulo the specified stabilizer row space.
    basis = {}

    def add(table, x):
        while x:
            j = x.bit_length() - 1
            if j not in table:
                table[j] = x
                return True
            x ^= table[j]
        return False

    for r in check.rows:
        add(basis, r)
    span = {}
    for r in stabilizer.rows:
        add(span, r)
    generators = []
    for j in range(check.cols):
        if j in basis:
            continue
        x = 1 << j
        for i in sorted(basis):
            if (x & basis[i]).bit_count() % 2:
                x |= 1 << i
        if add(span, x):
            generators.append(x)
    return generators


def paired(hx, hz):
    x, z = quotient(hz, hx), quotient(hx, hz)
    for i, a in enumerate(x):
        k = next(j for j in range(i, len(z)) if (a & z[j]).bit_count() % 2)
        z[k], z[i] = z[i], z[k]
        for j in range(len(z)):
            if i != j and (a & z[j]).bit_count() % 2:
                z[j] ^= z[i]
    return x, z


def distance(check, logical, limit):
    # Every inclusion-minimal nontrivial word has no nonempty proper
    # zero-syndrome subset. Translate one of its bits to 0 or 72.
    # At each unsatisfied row branch on its first remaining selected bit.
    columns = q.transpose(check).rows
    visits = 0

    def rec(word, syndrome, banned, left):
        nonlocal visits
        visits += 1
        if not syndrome:
            if any((word & x).bit_count() % 2 for x in logical):
                return word
            return 0
        if syndrome.bit_count() > 3 * left:
            return 0
        i = (syndrome & -syndrome).bit_length() - 1
        choices = check.rows[i] & ~banned
        while choices:
            bit = choices & -choices
            choices ^= bit
            banned |= bit
            w = rec(word | bit, syndrome ^ columns[bit.bit_length() - 1], banned, left - 1)
            if w:
                return w
        return 0

    for j in [0, 72]:
        w = rec(1 << j, columns[j], 1 << j, limit - 1)
        if w:
            return visits, w
    return visits, 0


def verify(code, hx, hz, prove=False):
    gross_code = code == "gross"
    n, k, d = (144, 12, 12) if gross_code else (hx.cols, 1, int(code[1:]))
    r = (n - k) // 2
    assert hx.cols == hz.cols == n and all(
        (x & z).bit_count() % 2 == 0 for x in hx.rows for z in hz.rows
    )
    assert all(q.gf2_rank(h) == r for h in (hx, hz))
    x, z = paired(hx, hz)
    assert len(x) == len(z) == k
    for i, a in enumerate(x):
        for j, b in enumerate(z):
            assert (a & b).bit_count() % 2 == (i == j)
    for h, ls in [(hz, x), (hx, z)]:
        assert not any((s & a).bit_count() % 2 for s in h.rows for a in ls)
    cert = {
        "n": n,
        "k": k,
        "d": d,
        "rank_x": r,
        "rank_z": r,
        "checks": len(hx.rows) + len(hz.rows),
        "lx": list(map(hex, x)),
        "lz": list(map(hex, z)),
    }
    if gross_code:
        for h in (hx, hz):
            assert len(h.rows) == 72 and all(a.bit_count() == 6 for a in h.rows)
            assert all(a.bit_count() == 3 for a in q.transpose(h).rows)
            # Explicit automorphism check for each generator of translations.
            for a, b in [(1, 0), (0, 1)]:
                perm = [(i // 72) * 72 + 6 * ((i // 6 + a) % 12) + (i + b) % 6 for i in range(144)]
                assert {sum(1 << perm[j] for j in q.set_bits(s)) for s in h.rows} == set(h.rows)
        if prove:
            for key, h, op in [("X", hz, z), ("Z", hx, x)]:
                visits, small = distance(h, op, 10)
                assert not small  # All zero-syndrome words are even (degree three).
                tries, w = distance(h, op, 12)
                assert w.bit_count() == 12 and not any((s & w).bit_count() % 2 for s in h.rows)
                assert any((s & w).bit_count() % 2 for s in op)
                cert[key] = {"nodes_through_10": visits, "nodes_to_witness": tries, "witness": hex(w)}
    else:
        if code.startswith("r"):
            assert n == d * d
            for h in (hx, hz):
                assert len(h.rows) == r
                assert sorted(s.bit_count() for s in h.rows) == [2] * (d - 1) + [4] * (r - d + 1)
        else:
            q.verify(f"surface_d{d}", hx, hz)
        rows = [((1 << d) - 1) << (i * d) for i in range(d)]
        cols = [sum(1 << (j * d + i) for j in range(d)) for i in range(d)]
        if code.startswith("r"):
            rows, cols = cols, rows
        for h, ls, op in [(hz, rows, z), (hx, cols, x)]:
            assert not any((s & a).bit_count() % 2 for s in h.rows for a in ls)
            assert all((a & op[0]).bit_count() % 2 for a in ls)
            assert sum(ls).bit_count() == d * d and all(a.bit_count() == d for a in ls)
    return cert


def prepare(root, prove=False):
    result = {}
    for name in CODES:
        hx, hz = build(name)
        item = verify(name, hx, hz, prove)
        q.save_stabilizers(root / name, hx, hz)
        for f in ("hx.txt", "hz.txt"):
            item[f] = hashlib.sha256((root / name / f).read_bytes()).hexdigest()
        result[name] = item
        print(name, item["n"], item["k"], item["d"], item["rank_x"], item["rank_z"], "PASS", flush=True)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--certificate", type=Path)
    args = ap.parse_args()
    doc = prepare(args.root, args.certificate is not None)
    if args.certificate:
        with args.certificate.open("x") as f:
            json.dump(doc, f, indent=2)
