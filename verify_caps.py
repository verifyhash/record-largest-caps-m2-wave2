#!/usr/bin/env python3
"""Standalone zero-dependency verifier for the complete 2791-cap in PG(10, 3)
and the complete 390-cap in PG(4, 13), their affine slices, linear code
parameters, Edel-Bierbrauer Theorem 8 corollaries, and fail-closed mutation
controls.

Requires Python 3 standard library only.
"""
import json
import pathlib
import random
import sys

HERE = pathlib.Path(__file__).resolve().parent


def parse_matrix(path: pathlib.Path, expected_rows: int, q: int):
    rows = []
    for line in path.read_text().splitlines():
        s = "".join(line.split())
        if not s or s.startswith("#"):
            continue
        vals = [int(ch, 16) for ch in s]
        for v in vals:
            if not (0 <= v < q):
                raise ValueError(f"Symbol {v} out of range for GF({q})")
        rows.append(vals)
        if len(rows) == expected_rows:
            break
    if len(rows) != expected_rows:
        raise ValueError(f"Expected {expected_rows} rows in {path}, got {len(rows)}")
    n = len(rows[0])
    if any(len(r) != n for r in rows):
        raise ValueError(f"Ragged matrix in {path}")
    cols = [tuple(rows[r][c] for r in range(expected_rows)) for c in range(n)]
    return rows, cols


def matrix_rank_prime(rows, q: int) -> int:
    m = len(rows)
    n = len(rows[0])
    A = [list(r) for r in rows]
    rank = 0
    for c in range(n):
        piv = None
        for r in range(rank, m):
            if A[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][c], q - 2, q)
        A[rank] = [(x * inv) % q for x in A[rank]]
        for r in range(m):
            if r != rank and A[r][c] != 0:
                f = A[r][c]
                A[r] = [(A[r][j] - f * A[rank][j]) % q for j in range(n)]
        rank += 1
        if rank == m:
            break
    return rank


def canon_prime(col, q: int):
    last = len(col) - 1
    while last >= 0 and col[last] == 0:
        last -= 1
    if last < 0:
        return None
    inv = pow(col[last], q - 2, q)
    return tuple((x * inv) % q for x in col)


# ==================== Fast exact GF(3)^11 bit-sliced verification ====================
def pack_gf3(col):
    lo = 0
    hi = 0
    for i, v in enumerate(col):
        if v == 1:
            lo |= 1 << i
        elif v == 2:
            hi |= 1 << i
    return lo, hi


def self_test_gf3_bitslice():
    """Verify bit-sliced GF(3)^11 arithmetic matches coordinate-wise mod 3."""
    rng = random.Random(152)
    mask11 = (1 << 11) - 1
    for _ in range(500):
        u = tuple(rng.randrange(3) for _ in range(11))
        v = tuple(rng.randrange(3) for _ in range(11))
        if not any(u) or not any(v):
            continue
        a0, a1 = pack_gf3(u)
        b0, b1 = pack_gf3(v)
        na = (~(a0 | a1)) & mask11
        nb = (~(b0 | b1)) & mask11
        s0 = (a0 & nb) | (na & b0) | (a1 & b1)
        s1 = (a1 & nb) | (na & b1) | (a0 & b0)
        if s1 > s0:
            s0, s1 = s1, s0
        exp = canon_prime(tuple((u[i] + v[i]) % 3 for i in range(11)), 3)
        if exp is None:
            assert s0 == 0 and s1 == 0
        else:
            assert (s0, s1) == pack_gf3(exp)


def verify_pg10_3_cap(cols, check_completeness=True):
    dim = 11
    V = (3**dim - 1) // 2
    mask11 = (1 << dim) - 1
    pts_lo = []
    pts_hi = []
    seen = set()
    for idx, col in enumerate(cols):
        c = canon_prime(col, 3)
        if c is None:
            return False, f"Zero column at {idx}"
        if c != col:
            return False, f"Non-canonical column at {idx}"
        lo, hi = pack_gf3(c)
        key = (lo << dim) | hi
        if key in seen:
            return False, f"Duplicate projective point at {idx}"
        seen.add(key)
        pts_lo.append(lo)
        pts_hi.append(hi)

    m = len(cols)
    sec_cnt = {} if check_completeness else None

    for i in range(m):
        a0 = pts_lo[i]
        a1 = pts_hi[i]
        na = (~(a0 | a1)) & mask11
        for j in range(i + 1, m):
            b0 = pts_lo[j]
            b1 = pts_hi[j]
            nb = (~(b0 | b1)) & mask11

            # Point p_i + p_j
            s0 = (a0 & nb) | (na & b0) | (a1 & b1)
            s1 = (a1 & nb) | (na & b1) | (a0 & b0)
            if s1 > s0:
                s0, s1 = s1, s0
            k1 = (s0 << dim) | s1
            if k1 in seen:
                return False, f"Collinear triple involving pair ({i}, {j}) via p_i + p_j"

            # Point p_i + 2*p_j = p_i - p_j (swap b0 <-> b1)
            t0 = (a0 & nb) | (na & b1) | (a1 & b0)
            t1 = (a1 & nb) | (na & b0) | (a0 & b1)
            if t1 > t0:
                t0, t1 = t1, t0
            k2 = (t0 << dim) | t1
            if k2 in seen:
                return False, f"Collinear triple involving pair ({i}, {j}) via p_i - p_j"

            if sec_cnt is not None:
                sec_cnt[k1] = sec_cnt.get(k1, 0) + 1
                sec_cnt[k2] = sec_cnt.get(k2, 0) + 1

    info = {"pairs_checked": m * (m - 1) // 2}
    if check_completeness:
        outside_total = V - m
        covered = len(sec_cnt)
        info["uncovered_outside_points"] = outside_total - covered
        info["min_secants_per_outside_point"] = 0 if covered < outside_total else min(sec_cnt.values())
        info["max_secants_per_outside_point"] = max(sec_cnt.values())
    return True, info


def verify_ag10_3_cap(ag_cols):
    """Verify no three points in AG(10, 3) satisfy x + y + z = 0 (mod 3)."""
    s = set(ag_cols)
    if len(s) != len(ag_cols):
        return False, "Duplicate affine point"
    m = len(ag_cols)
    mask10 = (1 << 10) - 1
    los = []
    his = []
    keys = set()
    for p in ag_cols:
        lo, hi = pack_gf3(p)
        los.append(lo)
        his.append(hi)
        keys.add((lo << 10) | hi)
    for i in range(m):
        a0, a1 = los[i], his[i]
        na = (~(a0 | a1)) & mask10
        for j in range(i + 1, m):
            b0, b1 = los[j], his[j]
            nb = (~(b0 | b1)) & mask10
            # z = -(x + y) mod 3 = swap(x + y)
            z1 = (a0 & nb) | (na & b0) | (a1 & b1)
            z0 = (a1 & nb) | (na & b1) | (a0 & b0)
            if ((z0 << 10) | z1) in keys:
                return False, f"Affine collinear triple in AG(10, 3) at ({i}, {j})"
    return True, {"pairs_checked": m * (m - 1) // 2}


# ==================== Exact GF(13)^5 verification ====================
def verify_pg_prime_cap(cols, q: int, dim: int, check_completeness=True):
    inv = [0] + [pow(a, q - 2, q) for a in range(1, q)]
    qpow = [q**i for i in range(dim + 1)]
    off = [0]
    for i in range(dim):
        off.append(off[-1] + qpow[i])
    V = off[dim]

    def encode(v):
        last = dim - 1
        while last >= 0 and v[last] == 0:
            last -= 1
        if last < 0:
            return -1
        sc = inv[v[last]]
        pid = off[last]
        for i in range(last):
            pid += ((v[i] * sc) % q) * qpow[i]
        return pid

    in_cap = bytearray(V)
    for idx, col in enumerate(cols):
        c = canon_prime(col, q)
        if c is None:
            return False, f"Zero column at {idx}"
        if c != col:
            return False, f"Non-canonical column at {idx}"
        pid = encode(c)
        if in_cap[pid]:
            return False, f"Duplicate projective point at {idx}"
        in_cap[pid] = 1

    sec_cnt = [0] * V if check_completeness else None
    m = len(cols)
    for i in range(m):
        u = cols[i]
        for j in range(i + 1, m):
            v = cols[j]
            for lam in range(1, q):
                w = [(u[r] + lam * v[r]) % q for r in range(dim)]
                pid = encode(w)
                if in_cap[pid]:
                    return False, f"Collinear triple involving pair ({i}, {j}) at lam={lam}"
                if sec_cnt is not None:
                    sec_cnt[pid] += 1

    info = {"pairs_checked": m * (m - 1) // 2}
    if check_completeness:
        outside_secs = [sec_cnt[x] for x in range(V) if not in_cap[x]]
        info["uncovered_outside_points"] = sum(1 for c in outside_secs if c == 0)
        info["min_secants_per_outside_point"] = min(outside_secs)
        info["max_secants_per_outside_point"] = max(outside_secs)
    return True, info


def verify_ag_prime_cap(ag_cols, q: int, dim: int):
    s = set(ag_cols)
    if len(s) != len(ag_cols):
        return False, "Duplicate affine point"
    m = len(ag_cols)
    for i in range(m):
        u = ag_cols[i]
        for j in range(i + 1, m):
            v = ag_cols[j]
            diff = [(v[r] - u[r]) % q for r in range(dim)]
            for t in range(2, q):
                w = tuple((u[r] + t * diff[r]) % q for r in range(dim))
                if w in s:
                    return False, f"Affine collinear triple at ({i}, {j}), t={t}"
    return True, {"pairs_checked": m * (m - 1) // 2}


def main():
    self_test_gf3_bitslice()
    index = json.loads((HERE / "caps" / "index.json").read_text())

    # ---------- 1. Verify PG(10, 3) 2791-cap ----------
    c1 = index["caps"][0]
    pg10_rows, pg10_cols = parse_matrix(HERE / c1["files"]["pg_cap"], 11, 3)
    assert len(pg10_cols) == c1["cap_size"] == 2791
    rank1 = matrix_rank_prime(pg10_rows, 3)
    assert rank1 == c1["linear_code"]["parity_check_rank"] == 11
    ball1 = 1 + 2791 * 2 + (2791 * 2790 // 2) * 4
    assert ball1 == c1["linear_code"]["sphere_packing_ball_r2"] > 3**11

    ok1, info1 = verify_pg10_3_cap(pg10_cols, check_completeness=True)
    assert ok1, f"PG(10, 3) verification failed: {info1}"
    assert info1["uncovered_outside_points"] == 0
    assert info1["min_secants_per_outside_point"] == c1["min_secants_per_outside_point"]
    assert info1["max_secants_per_outside_point"] == c1["max_secants_per_outside_point"]

    last_wt1 = sum(1 for x in pg10_rows[10] if x != 0)
    assert last_wt1 == c1["hyperplane_spectrum"]["last_row_weight"] == 2257
    wd1 = c1["hyperplane_spectrum"]["dual_weight_distribution"]
    assert sum(wd1.values()) == 3**11

    ag10_rows, ag10_cols = parse_matrix(HERE / c1["files"]["ag_cap"], 10, 3)
    assert len(ag10_cols) == c1["affine_slice"]["cap_size"] == 2257
    assert ag10_cols == [c[:10] for c in pg10_cols if c[10] == 1]
    ok_ag1, _ = verify_ag10_3_cap(ag10_cols)
    assert ok_ag1

    # Theorem 8 arithmetic for PG(10, 3)
    assert 9 * 2791 + 1 == c1["theorem8_corollaries"][0]["new_lower_bound"] == 25120
    assert 20 * 2791 == c1["theorem8_corollaries"][1]["new_lower_bound"] == 55820
    assert 45 * 2791 + 11 == c1["theorem8_corollaries"][2]["new_lower_bound"] == 125606
    assert 112 * 2791 == c1["theorem8_corollaries"][3]["new_lower_bound"] == 312592

    # Fail-closed mutation control for PG(10, 3)
    mut1 = canon_prime(tuple((pg10_cols[0][r] + pg10_cols[1][r]) % 3 for r in range(11)), 3)
    ok_mut1, msg_mut1 = verify_pg10_3_cap(list(pg10_cols[:-1]) + [mut1], check_completeness=False)
    assert not ok_mut1, "CRITICAL: PG(10, 3) fail-closed mutation control unexpectedly PASSED!"

    # ---------- 2. Verify PG(4, 13) 390-cap ----------
    c2 = index["caps"][1]
    pg4_rows, pg4_cols = parse_matrix(HERE / c2["files"]["pg_cap"], 5, 13)
    assert len(pg4_cols) == c2["cap_size"] == 390
    rank2 = matrix_rank_prime(pg4_rows, 13)
    assert rank2 == c2["linear_code"]["parity_check_rank"] == 5
    ball2 = 1 + 390 * 12 + (390 * 389 // 2) * 144
    assert ball2 == c2["linear_code"]["sphere_packing_ball_r2"] > 13**5

    ok2, info2 = verify_pg_prime_cap(pg4_cols, 13, 5, check_completeness=True)
    assert ok2, f"PG(4, 13) verification failed: {info2}"
    assert info2["uncovered_outside_points"] == 0
    assert info2["min_secants_per_outside_point"] == c2["min_secants_per_outside_point"]
    assert info2["max_secants_per_outside_point"] == c2["max_secants_per_outside_point"]

    last_wt2 = sum(1 for x in pg4_rows[4] if x != 0)
    assert last_wt2 == c2["hyperplane_spectrum"]["last_row_weight"] == 388
    wd2 = c2["hyperplane_spectrum"]["dual_weight_distribution"]
    assert sum(wd2.values()) == 13**5

    ag4_rows, ag4_cols = parse_matrix(HERE / c2["files"]["ag_cap"], 4, 13)
    assert len(ag4_cols) == c2["affine_slice"]["cap_size"] == 388
    assert ag4_cols == [c[:4] for c in pg4_cols if c[4] == 1]
    ok_ag2, _ = verify_ag_prime_cap(ag4_cols, 13, 4)
    assert ok_ag2

    # Theorem 8 arithmetic for PG(4, 13)
    assert 388 * 170 + 2 == c2["theorem8_corollaries"][0]["new_lower_bound"] == 65962
    assert 388 * 390 + 2 == c2["theorem8_corollaries"][1]["new_lower_bound"] == 151322

    # Fail-closed mutation control for PG(4, 13)
    mut2 = canon_prime(tuple((pg4_cols[0][r] + pg4_cols[1][r]) % 13 for r in range(5)), 13)
    ok_mut2, msg_mut2 = verify_pg_prime_cap(list(pg4_cols[:-1]) + [mut2], 13, 5, check_completeness=False)
    assert not ok_mut2, "CRITICAL: PG(4, 13) fail-closed mutation control unexpectedly PASSED!"

    print(f"[PASS] PG(10, 3) 2791-cap verified: 0 collinear triples across {info1['pairs_checked']:,} pairs (complete, min_sec={info1['min_secants_per_outside_point']}), code [2791, 2780, 4]_3 (rank={rank1}).")
    print(f"[PASS] AG(10, 3) 2257-cap affine slice verified (hyperplane x_10=0 meets cap in 534 points).")
    print(f"[PASS] PG(4, 13) 390-cap verified: 0 collinear triples across {info2['pairs_checked']:,} pairs (complete, min_sec={info2['min_secants_per_outside_point']}), code [390, 385, 4]_13 (rank={rank2}).")
    print(f"[PASS] AG(4, 13) 388-cap affine slice verified (hyperplane x_4=0 meets cap in 2 points).")
    print(f"[PASS] Theorem 8 corollaries verified: m_2(13,3)>=25120, m_2(14,3)>=55820, m_2(15,3)>=125606, m_2(16,3)>=312592, m_2(7,13)>=65962, m_2(8,13)>=151322.")
    print(f"[PASS] Dual fail-closed mutation controls rejected collinear perturbations: [{msg_mut1}] | [{msg_mut2}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
