#!/usr/bin/env python3
"""Panteleev--Kalachev (2021), Sections 4.2/5 and Appendix B, codes A1--C2.

Only Python's standard library is needed. Binary rows are Python integers:
bit j is matrix column j. The saved files use the repository's dense format.
"""

import argparse
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


@dataclass
class Matrix:
    rows: list[int]
    cols: int


def set_bits(value):
    while value:
        bit = value & -value
        yield bit.bit_length() - 1
        value ^= bit


def circulant(ell, exponents):
    """Sum P**s over GF(2), P[r,c]=1 iff r=(c+1) mod ell (Section 4.2).

    Polynomial coefficients form the FIRST COLUMN, not the first row.
    Exponents are reduced modulo ell; repeated terms cancel over GF(2).
    """
    rows = []
    for r in range(ell):
        row = 0
        for s in exponents:
            row ^= 1 << ((r - s) % ell)
        rows.append(row)
    return Matrix(rows, ell)


def polynomial_matrix(ell, coefficients):
    """Expand a rectangular matrix of exponent tuples; () is the zero block."""
    blocks = {p: circulant(ell, p).rows for row in coefficients for p in row}
    rows = []
    for block_row in coefficients:
        for r in range(ell):
            rows.append(sum(blocks[p][r] << (j * ell) for j, p in enumerate(block_row)))
    return Matrix(rows, len(coefficients[0]) * ell)


def transpose(matrix):
    rows = [0] * matrix.cols
    for i, row in enumerate(matrix.rows):
        for j in set_bits(row):
            rows[j] |= 1 << i
    return Matrix(rows, len(matrix.rows))


def identity(size):
    return Matrix([1 << i for i in range(size)], size)


def hstack(left, right):
    return Matrix([a | (b << left.cols) for a, b in zip(left.rows, right.rows)],
                  left.cols + right.cols)


def kronecker(left, right):
    rows = []
    for a in left.rows:
        columns = list(set_bits(a))
        for b in right.rows:
            rows.append(sum(b << (j * right.cols) for j in columns))
    return Matrix(rows, left.cols * right.cols)


def ghp(ell, coefficients, b):
    """Section 5.2, Eq. (16): HX=[A,b I_m], HZ=[b^T I_n,A*]."""
    m, n = len(coefficients), len(coefficients[0])
    a = polynomial_matrix(ell, coefficients)
    block_b = circulant(ell, b)
    hx = hstack(a, kronecker(identity(m), block_b))
    hz = hstack(kronecker(identity(n), transpose(block_b)), transpose(a))
    return hx, hz


def gb(ell, a, b):
    """Section 4: HX=[a(P),b(P)], HZ=[b(P)^T,a(P)^T]."""
    return ghp(ell, [[a]], b)


def hp(a, b):
    """Section 5.1 hypergraph product, including rectangular binary inputs."""
    ma, na = len(a.rows), a.cols
    mb, nb = len(b.rows), b.cols
    hx = hstack(kronecker(a, identity(mb)), kronecker(identity(ma), b))
    hz = hstack(kronecker(identity(na), transpose(b)),
                kronecker(transpose(a), identity(nb)))
    return hx, hz


def surface_code(distance):
    """Unrotated planar [[d²+(d-1)²,1,d]], the open repetition-code product.

    First d² qubits are (row,column) on a d by d grid; the remaining
    (d-1)² qubits lie between them. Checks have weight 3 at the boundary, 4 inside.
    """
    repetition = Matrix([3 << j for j in range(distance - 1)], distance)
    return hp(repetition, transpose(repetition))


SURFACE_CODES = {f"surface_d{d}": d for d in (3, 5, 7, 9, 11, 13)}


# Appendix B: only the original polynomial parameters, never binary matrices.
GB_PARAMETERS = {
    "A1": (127, (0, 15, 20, 28, 66), (0, 58, 59, 100, 121)),
    "A2": (63, (0, 1, 14, 16, 22), (0, 3, 13, 20, 42)),
    "A3": (24, (0, 2, 8, 15), (0, 2, 12, 17)),
    "A4": (23, (0, 5, 8, 12), (0, 1, 5, 7)),
    "A5": (90, (0, 28, 80, 89), (0, 2, 21, 25)),
    "A6": (450, (0, 97, 372, 425), (0, 50, 265, 390)),
}

# Entries below are MONOMIAL EXPONENTS: None means 0; exponent 0 means 1.
GHP_PARAMETERS = {
    "B1": (63, (0, 1, 6), [
        [27, None, None, None, None, 0, 54],
        [54, 27, None, None, None, None, 0],
        [0, 54, 27, None, None, None, None],
        [None, 0, 54, 27, None, None, None],
        [None, None, 0, 54, 27, None, None],
        [None, None, None, 0, 54, 27, None],
        [None, None, None, None, 0, 54, 27],
    ]),
    "B2": (63, (0, 1, 6), [
        [27, None, None, 0, 18, 27, 0],
        [0, 27, None, None, 0, 18, 27],
        [27, 0, 27, None, None, 0, 18],
        [18, 27, 0, 27, None, None, 0],
        [0, 18, 27, 0, 27, None, None],
        [None, 0, 18, 27, 0, 27, None],
        [None, None, 0, 18, 27, 0, 27],
    ]),
    "B3": (127, (0, 1, 7), [
        [0, None, 51, 52, None],
        [None, 0, None, 111, 20],
        [0, None, 98, None, 122],
        [0, 80, None, 119, None],
        [None, 0, 5, None, 106],
    ]),
}

HP_PARAMETERS = {
    "C1": (63, (0, 3, 34, 41, 57)),
    "C2": (31, (0, 2, 5)),
}

# Table 1: N, K, row weight, column weights of EACH original CSS matrix.
# B2 has equal numbers of weight-3 and weight-5 columns.
TABLE1 = {
    "A1": (254, 28, 10, (5,)),
    "A2": (126, 28, 10, (5,)),
    "A3": (48, 6, 8, (4,)),
    "A4": (46, 2, 8, (4,)),
    "A5": (180, 10, 8, (4,)),
    "A6": (900, 50, 8, (4,)),
    "B1": (882, 24, 6, (3,)),
    "B2": (882, 48, 8, (3, 5)),
    "B3": (1270, 28, 6, (3,)),
    "C1": (7938, 578, 10, (5,)),
    "C2": (1922, 50, 6, (3,)),
}


def build_code(name):
    if name in SURFACE_CODES:
        return surface_code(SURFACE_CODES[name])
    if name in GB_PARAMETERS:
        return gb(*GB_PARAMETERS[name])
    if name in GHP_PARAMETERS:
        ell, b, monomials = GHP_PARAMETERS[name]
        coefficients = [[() if s is None else (s,) for s in row] for row in monomials]
        return ghp(ell, coefficients, b)
    ell, h = HP_PARAMETERS[name]
    classical = circulant(ell, h)
    return hp(classical, classical)


def gf2_rank(matrix):
    """Eliminate temporary integer rows without changing the Tanner graph."""
    basis = {}
    for row in matrix.rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def verify(name, hx, hz):
    if name in SURFACE_CODES:
        d = SURFACE_CODES[name]
        n = d*d + (d-1)**2
        weights = Counter({3: 2*(d-1), 4: (d-1)*(d-2)})
        if any(h.cols != n or len(h.rows) != d*(d-1) or
               gf2_rank(h) != d*(d-1) or Counter(r.bit_count() for r in h.rows) != weights
               for h in (hx, hz)):
            raise ValueError(f"{name}: invalid planar dimensions/rank/boundary weights")
        if any((x & z).bit_count() % 2 for x in hx.rows for z in hz.rows):
            raise ValueError(f"{name}: H_X H_Z^T != 0")
        return d*(d-1), d*(d-1)
    n, k, row_weight, column_weights = TABLE1[name]
    if hx.cols != n or hz.cols != n or len(hx.rows) != n // 2 or len(hz.rows) != n // 2:
        raise ValueError(f"{name}: CSS matrix dimensions disagree with Appendix B")
    tx, tz = transpose(hx), transpose(hz)
    for row in hx.rows:
        product = 0
        for j in set_bits(row):
            product ^= tz.rows[j]
        if product:
            raise ValueError(f"{name}: H_X H_Z^T != 0")
    ranks = gf2_rank(hx), gf2_rank(hz)
    if n - sum(ranks) != k or ranks != ((n - k) // 2,) * 2:
        raise ValueError(f"{name}: ranks {ranks}, K={n - sum(ranks)} disagree with Table 1")
    expected_columns = Counter({w: n // len(column_weights) for w in column_weights})
    for label, matrix, transposed in (("H_X", hx, tx), ("H_Z", hz, tz)):
        if Counter(row.bit_count() for row in matrix.rows) != Counter({row_weight: n // 2}):
            raise ValueError(f"{name}: {label} row weights disagree with Table 1")
        if Counter(row.bit_count() for row in transposed.rows) != expected_columns:
            raise ValueError(f"{name}: {label} column weights disagree with Table 1")
    return ranks


def write_matrix(path, rows, cols):
    """Write bit j as token j; zero padding is streamed, not densely allocated."""
    blank = bytearray(b"0 " * cols)
    blank[-1] = ord("\n")
    with path.open("wb") as stream:
        stream.write(f"{len(rows)} {cols}\n".encode("ascii"))
        for row in rows:
            line = blank.copy()
            for j in set_bits(row):
                line[2 * j] = ord("1")
            stream.write(line)


def save_stabilizers(directory, hx, hz):
    """Repository convention: hx=[H_X;0], hz=[0;H_Z], including redundant rows."""
    directory.mkdir(parents=True, exist_ok=True)
    write_matrix(directory / "hx.txt", hx.rows + [0] * len(hz.rows), hx.cols)
    write_matrix(directory / "hz.txt", [0] * len(hx.rows) + hz.rows, hz.cols)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--code", required=True, choices=[*TABLE1, *SURFACE_CODES, "all", "surface"],
                        help="Appendix B code, all 11 codes, or surface (all d=3/5/7/9/11/13)")
    args = parser.parse_args()
    destination = Path(__file__).resolve().parents[1] / "assets" / "quantum"
    names = TABLE1 if args.code == "all" else SURFACE_CODES if args.code == "surface" else [args.code]
    for name in names:
        hx, hz = build_code(name)
        rx, rz = verify(name, hx, hz)
        save_stabilizers(destination / name, hx, hz)
        if name in SURFACE_CODES:
            print(f"{name} (planar): [[{hx.cols},1,{SURFACE_CODES[name]}]] "
                  f"rank_X/Z={rx}/{rz} CSS OK -> {destination / name}", flush=True)
            continue
        n, k, wr, wc = TABLE1[name]
        family = "GB" if name in GB_PARAMETERS else "GHP" if name in GHP_PARAMETERS else "HP"
        print(f"{name} ({family}): N={n} K={k} rank_X/Z={rx}/{rz} "
              f"w_r={wr} w_c={','.join(map(str, wc))} CSS OK; "
              f"hx/hz={len(hx.rows) + len(hz.rows)}x{n} -> {destination / name}", flush=True)


if __name__ == "__main__":
    main()
