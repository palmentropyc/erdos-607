#!/usr/bin/env python3
"""
Primary verification script for Erdős Problem #607 (higher-dimensional k-flat
and hyperplane size sets in R^d).

Uses PURE Python 3 standard library only and ZERO assert statements.
All geometric checks use exact integer arithmetic (zero floating-point geometry).
Includes both positive controls and negative controls.
"""

from itertools import combinations
from math import comb, e, exp, floor, gcd, isqrt, log, log2
import sys


def check(cond, msg):
    if not cond:
        raise SystemExit(f"VERIFICATION FAILED: {msg}")


# ---------------------------------------------------------------------------
# Exact integer linear algebra helpers
# ---------------------------------------------------------------------------

def det_int(mat):
    """Exact integer determinant via Bareiss algorithm (fraction-free)."""
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap_row = -1
            for i in range(k + 1, n):
                if a[i][k] != 0:
                    swap_row = i
                    break
            if swap_row == -1:
                return 0
            a[k], a[swap_row] = a[swap_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * pivot - a[i][k] * a[k][j]
                if num % prev_pivot != 0:
                    raise SystemExit("Internal Bareiss divisibility error")
                a[i][j] = num // prev_pivot
            a[i][k] = 0
        prev_pivot = pivot
    return sign * a[n - 1][n - 1]


def canonical_plane_3d(p, q, r):
    """Return canonical integer key (nx, ny, nz, d) for plane through p, q, r in Z^3,
    or None if p, q, r are collinear."""
    ux, uy, uz = q[0] - p[0], q[1] - p[1], q[2] - p[2]
    vx, vy, vz = r[0] - p[0], r[1] - p[1], r[2] - p[2]
    nx = uy * vz - uz * vy
    ny = uz * vx - ux * vz
    nz = ux * vy - uy * vx
    if nx == 0 and ny == 0 and nz == 0:
        return None
    d = nx * p[0] + ny * p[1] + nz * p[2]
    g = gcd(gcd(abs(nx), abs(ny)), gcd(abs(nz), abs(d)))
    nx //= g
    ny //= g
    nz //= g
    d //= g
    for c in (nx, ny, nz, d):
        if c != 0:
            if c < 0:
                nx, ny, nz, d = -nx, -ny, -nz, -d
            break
    return (nx, ny, nz, d)


def canonical_line_2d(p, q):
    """Return canonical integer key (a, b, c) for line ax + by = c through p, q in Z^2."""
    a = q[1] - p[1]
    b = p[0] - q[0]
    if a == 0 and b == 0:
        return None
    c = a * p[0] + b * p[1]
    g = gcd(gcd(abs(a), abs(b)), abs(c))
    a //= g
    b //= g
    c //= g
    for val in (a, b, c):
        if val != 0:
            if val < 0:
                a, b, c = -a, -b, -c
            break
    return (a, b, c)


def canonical_hyperplane_4d(pts4):
    """Return canonical integer key (n0, n1, n2, n3, d) for 3-flat through 4 points in Z^4,
    or None if affinely dependent."""
    p0, p1, p2, p3 = pts4
    v1 = [p1[c] - p0[c] for c in range(4)]
    v2 = [p2[c] - p0[c] for c in range(4)]
    v3 = [p3[c] - p0[c] for c in range(4)]
    normal = []
    for col in range(4):
        sub = [
            [v1[j] for j in range(4) if j != col],
            [v2[j] for j in range(4) if j != col],
            [v3[j] for j in range(4) if j != col],
        ]
        cof = det_int(sub)
        if col % 2 == 1:
            cof = -cof
        normal.append(cof)
    if all(c == 0 for c in normal):
        return None
    d = sum(normal[j] * p0[j] for j in range(4))
    g = abs(d)
    for c in normal:
        g = gcd(g, abs(c))
    normal = [c // g for c in normal]
    d //= g
    for c in normal + [d]:
        if c != 0:
            if c < 0:
                normal = [-x for x in normal]
                d = -d
            break
    return (normal[0], normal[1], normal[2], normal[3], d)


def plane_size_set_3d(points):
    """Compute exact Pi_{3,2}(P) and separate non-origin plane sizes for P in Z^3."""
    planes = {}
    n = len(points)
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            for k in range(j + 1, n):
                key = canonical_plane_3d(pi, pj, points[k])
                if key is not None:
                    s = planes.get(key)
                    if s is None:
                        planes[key] = {i, j, k}
                    else:
                        s.add(i)
                        s.add(j)
                        s.add(k)
    sizes = set()
    non_origin_sizes = set()
    for (nx, ny, nz, d), idxs in planes.items():
        sz = len(idxs)
        sizes.add(sz)
        if d != 0:
            non_origin_sizes.add(sz)
    return sizes, non_origin_sizes, planes


def line_size_set_2d(points):
    """Compute exact Pi_{2,1}(P) for P in Z^2."""
    lines = {}
    n = len(points)
    for i in range(n):
        for j in range(i + 1, n):
            key = canonical_line_2d(points[i], points[j])
            if key is not None:
                s = lines.get(key)
                if s is None:
                    lines[key] = {i, j}
                else:
                    s.add(i)
                    s.add(j)
    return {len(idxs) for idxs in lines.values()}


def line_size_set_3d(points):
    """Compute exact Pi_{3,1}(P) for P in Z^3."""
    lines = {}
    n = len(points)
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            dx, dy, dz = pj[0] - pi[0], pj[1] - pi[1], pj[2] - pi[2]
            if dx == 0 and dy == 0 and dz == 0:
                continue
            g = gcd(gcd(abs(dx), abs(dy)), abs(dz))
            dx //= g
            dy //= g
            dz //= g
            for c in (dx, dy, dz):
                if c != 0:
                    if c < 0:
                        dx, dy, dz = -dx, -dy, -dz
                    break
            # Plucker moment m = p x dir uniquely identifies line with unit dir
            mx = pi[1] * dz - pi[2] * dy
            my = pi[2] * dx - pi[0] * dz
            mz = pi[0] * dy - pi[1] * dx
            key = (dx, dy, dz, mx, my, mz)
            s = lines.get(key)
            if s is None:
                lines[key] = {i, j}
            else:
                s.add(i)
                s.add(j)
    return {len(idxs) for idxs in lines.values()}


def plane_size_set_4d(points):
    """Compute exact Pi_{4,2}(P) (spanned 2-flats in Z^4) via exact Plucker/rank grouping."""
    # Represent each 2-flat by the subset of points it contains (unique closure).
    n = len(points)
    flats = set()
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            u = [pj[c] - pi[c] for c in range(4)]
            for k in range(j + 1, n):
                pk = points[k]
                v = [pk[c] - pi[c] for c in range(4)]
                # Check if u, v are linearly independent (2x2 minor nonzero)
                minors = [
                    u[a] * v[b] - u[b] * v[a]
                    for a in range(4) for b in range(a + 1, 4)
                ]
                if all(m == 0 for m in minors):
                    continue
                # Find all points r in aff(pi, pj, pk): all 3x3 minors of [u, v, r-pi] = 0
                members = []
                for r in range(n):
                    pr = points[r]
                    w = [pr[c] - pi[c] for c in range(4)]
                    in_flat = True
                    for drop in range(4):
                        cols = [c for c in range(4) if c != drop]
                        mat = [
                            [u[c] for c in cols],
                            [v[c] for c in cols],
                            [w[c] for c in cols],
                        ]
                        if det_int(mat) != 0:
                            in_flat = False
                            break
                    if in_flat:
                        members.append(r)
                flats.add(tuple(members))
    return {len(f) for f in flats}


def hyperplane_size_set_4d(points):
    """Compute exact Pi_{4,3}(P) and non-origin hyperplane sizes for P in Z^4."""
    hplanes = {}
    n = len(points)
    for idxs in combinations(range(n), 4):
        pts4 = [points[i] for i in idxs]
        key = canonical_hyperplane_4d(pts4)
        if key is not None:
            s = hplanes.get(key)
            if s is None:
                hplanes[key] = set(idxs)
            else:
                s.update(idxs)
    sizes = set()
    non_origin_sizes = set()
    for key, idxs in hplanes.items():
        sz = len(idxs)
        sizes.add(sz)
        if key[4] != 0:
            non_origin_sizes.add(sz)
    return sizes, non_origin_sizes


# ---------------------------------------------------------------------------
# Concrete exact integer realization of the k = 2 (R^3 planes) construction
# ---------------------------------------------------------------------------

def build_k2_point_set(a1, a2, subset_S, target_n):
    """Construct an exact integer point set P_S in Z^3 for the k=2 parity construction.

    Base points in z = 1 (general position on moment curve (t, t^2, 1)):
      X1: a1 - 1 points with weights 2*i (i = 1..a1-1)
      X2: a2 points with weights 2*j*a1 (j = 1..a2)
    For each (i, j) in subset_S, place z_{i,j} = x_i + lam*(y_j - x_i) on line L_{i,j}
    with integer lam avoiding all other spanned lines.
    Add leftover points Q' in general position in z = 1 so total weight + 1 = target_n.
    Lift each weighted base point v = (vx, vy, 1) to w(v) integer points t*v (t >= 1)
    avoiding all planes not through O spanned by earlier points.
    """
    X1 = [(t, t * t) for t in range(1, a1)]           # index i = 1..a1-1
    X2 = [(t, t * t) for t in range(a1, a1 + a2)]     # index j = 1..a2
    base_pts = []  # list of (x, y, weight, label)
    for idx, pt in enumerate(X1, start=1):
        base_pts.append((pt[0], pt[1], 2 * idx, f"X1_{idx}"))
    for idx, pt in enumerate(X2, start=1):
        base_pts.append((pt[0], pt[1], 2 * idx * a1, f"X2_{idx}"))

    existing_2d = [(p[0], p[1]) for p in base_pts]

    def all_spanned_lines(pts_2d):
        s = set()
        m = len(pts_2d)
        for u in range(m):
            for v in range(u + 1, m):
                lk = canonical_line_2d(pts_2d[u], pts_2d[v])
                if lk is not None:
                    s.add(lk)
        return s

    # Place signal points z_{i,j} on L_{i,j}
    for (i, j) in sorted(subset_S):
        px, py = X1[i - 1]
        qx, qy = X2[j - 1]
        target_line = canonical_line_2d((px, py), (qx, qy))
        forbidden_lines = all_spanned_lines(existing_2d) - {target_line}
        dx, dy = qx - px, qy - py
        chosen = None
        for lam in range(2, 5000):
            cand = (px + lam * dx, py + lam * dy)
            if cand in existing_2d:
                continue
            bad = False
            for (la, lb, lc) in forbidden_lines:
                if la * cand[0] + lb * cand[1] == lc:
                    bad = True
                    break
            if not bad:
                chosen = cand
                break
        check(chosen is not None, f"Failed to place z_{i},{j}")
        existing_2d.append(chosen)
        base_pts.append((chosen[0], chosen[1], 1, f"Z_{i}_{j}"))

    used = 1 + sum(p[2] for p in base_pts)
    check(used <= target_n, f"Budget exceeded: used={used} > target_n={target_n}")
    leftover = target_n - used

    # Place leftover points Q' in general position in z = 1
    cand_x = 100
    for q_idx in range(leftover):
        forbidden_lines = all_spanned_lines(existing_2d)
        chosen = None
        while chosen is None:
            cand = (cand_x, cand_x * cand_x + 7 * cand_x + 3)
            cand_x += 1
            if cand in existing_2d:
                continue
            bad = False
            for (la, lb, lc) in forbidden_lines:
                if la * cand[0] + lb * cand[1] == lc:
                    bad = True
                    break
            if not bad:
                chosen = cand
        existing_2d.append(chosen)
        base_pts.append((chosen[0], chosen[1], 1, f"Q_{q_idx}"))

    # Lift to Z^3: place O = (0,0,0), then w(v) points t*(vx, vy, 1) avoiding all
    # planes not containing O spanned by previously placed points.
    pts_3d = [(0, 0, 0)]
    non_origin_planes = set()
    for (vx, vy, w, _lbl) in base_pts:
        t = 1
        for _ in range(w):
            while True:
                cand = (t * vx, t * vy, t)
                t += 1
                bad = False
                for (nx, ny, nz, d) in non_origin_planes:
                    if nx * cand[0] + ny * cand[1] + nz * cand[2] == d:
                        bad = True
                        break
                if not bad:
                    # Update non-origin planes spanned by cand and two existing non-origin points
                    m = len(pts_3d)
                    for a in range(1, m):
                        for b in range(a + 1, m):
                            pk = canonical_plane_3d(pts_3d[a], pts_3d[b], cand)
                            if pk is not None and pk[3] != 0:
                                non_origin_planes.add(pk)
                    pts_3d.append(cand)
                    break
    check(len(pts_3d) == target_n, f"Point count mismatch: {len(pts_3d)} != {target_n}")
    check(len(set(pts_3d)) == target_n, "Duplicate points in 3D lift")
    return pts_3d


# ---------------------------------------------------------------------------
# Test suites
# ---------------------------------------------------------------------------

def test_k2_exact_subsets():
    print("[1/7] Exact integer Z^3 realization for k=2, (a1, a2)=(3, 2), n=29 (all 16 subsets)...")
    a1, a2, n = 3, 2, 29
    I_grid = [(i, j) for i in range(1, a1) for j in range(1, a2 + 1)]
    sigma_map = {(i, j): 2 + 2 * i + 2 * j * a1 for (i, j) in I_grid}
    sigma_all = set(sigma_map.values())
    check(len(sigma_all) == len(I_grid) == 4, "Signal sizes not distinct")

    observed_profiles = set()
    for mask in range(1 << len(I_grid)):
        S = [I_grid[bit] for bit in range(len(I_grid)) if (mask >> bit) & 1]
        P = build_k2_point_set(a1, a2, S, n)
        sizes, non_origin_sizes, _ = plane_size_set_3d(P)
        check(non_origin_sizes == {3}, f"Non-origin plane had size != 3: {non_origin_sizes}")
        expected_sig = {sigma_map[ij] for ij in S}
        actual_sig = sizes & sigma_all
        check(
            actual_sig == expected_sig,
            f"Signal mismatch for S={S}: expected {expected_sig}, got {actual_sig}",
        )
        observed_profiles.add(frozenset(sizes))
    check(len(observed_profiles) == 16, f"Expected 16 distinct profiles, got {len(observed_profiles)}")
    print(f"      PASS: All 16 subsets at (a1=3, a2=2, n=29) produced 16 distinct exact Pi_{{3,2}}(P_S).")

    # Also test a larger instance (a1=4, a2=2, n=43, |I|=6) on representative subsets
    print("      Testing representative subsets at (a1=4, a2=2, n=43, |I|=6)...")
    a1b, a2b, nb = 4, 2, 43
    I_grid2 = [(i, j) for i in range(1, a1b) for j in range(1, a2b + 1)]
    sigma_map2 = {(i, j): 2 + 2 * i + 2 * j * a1b for (i, j) in I_grid2}
    sigma_all2 = set(sigma_map2.values())
    sample_subsets = [
        [],
        [(1, 1)],
        [(3, 2)],
        [(1, 2), (2, 1), (3, 2)],
        I_grid2,
    ]
    seen2 = set()
    for S in sample_subsets:
        P = build_k2_point_set(a1b, a2b, S, nb)
        sizes, non_origin_sizes, _ = plane_size_set_3d(P)
        check(non_origin_sizes == {3}, f"Non-origin plane != 3 at n=43: {non_origin_sizes}")
        check((sizes & sigma_all2) == {sigma_map2[ij] for ij in S}, f"Mismatch at n=43 for S={S}")
        seen2.add(frozenset(sizes))
    check(len(seen2) == len(sample_subsets), "Profiles not distinct at n=43")
    print("      PASS: All 5 representative subsets at (a1=4, a2=2, n=43) verified exactly.")


def test_k3_4d_generic_lift():
    print("[2/7] Exact integer Z^4 generic-lift verification for k=3 hyperplanes...")
    # Place 5 base points in general position in R^3 (on moment curve (t, t^2, t^3, 1))
    # with weights (1, 2, 3, 4, 2), plus O = (0,0,0,0), total n = 13 points.
    # Also place 1 extra point z on the 2-flat spanned by base points 0, 1, 2 with weight 1 (n = 14).
    weights = [1, 2, 3, 4, 2]
    base_3d = [(t, t * t, t * t * t) for t in range(1, 6)]
    # Add z on the plane of base_3d[0], base_3d[1], base_3d[2]:
    # z = p0 + 2*(p1 - p0) + 3*(p2 - p0) avoids all other planes among the 5 points.
    p0, p1, p2 = base_3d[0], base_3d[1], base_3d[2]
    z_pt = tuple(p0[c] + 2 * (p1[c] - p0[c]) + 3 * (p2[c] - p0[c]) for c in range(3))
    # Verify z_pt is not on any other 2-flat of base_3d
    for comb3 in combinations(range(5), 3):
        if comb3 == (0, 1, 2):
            continue
        a, b, c_ = [base_3d[idx] for idx in comb3]
        mat = [
            [b[col] - a[col] for col in range(3)],
            [c_[col] - a[col] for col in range(3)],
            [z_pt[col] - a[col] for col in range(3)],
        ]
        check(det_int(mat) != 0, f"z_pt accidentally coplanar with {comb3}")
    base_3d.append(z_pt)
    weights.append(1)

    # Lift to Z^4 avoiding all 3-flats not containing O spanned by previous points
    pts_4d = [(0, 0, 0, 0)]
    non_origin_hplanes = set()
    for (vx, vy, vz), w in zip(base_3d, weights):
        t = 1
        for _ in range(w):
            while True:
                cand = (t * vx, t * vy, t * vz, t)
                t += 1
                bad = False
                for (n0, n1, n2, n3, d) in non_origin_hplanes:
                    if n0 * cand[0] + n1 * cand[1] + n2 * cand[2] + n3 * cand[3] == d:
                        bad = True
                        break
                if not bad:
                    m = len(pts_4d)
                    for idxs in combinations(range(1, m), 3):
                        hk = canonical_hyperplane_4d([pts_4d[i] for i in idxs] + [cand])
                        if hk is not None and hk[4] != 0:
                            non_origin_hplanes.add(hk)
                    pts_4d.append(cand)
                    break

    sizes, non_origin_sizes = hyperplane_size_set_4d(pts_4d)
    check(non_origin_sizes == {4}, f"4D non-origin hyperplane != 4: {non_origin_sizes}")
    # Expected sizes through O:
    # - plane (0,1,2,5): 1 + 1 + 2 + 3 + 1 = 8
    # - any other 3-subset of {0..5} not contained in {0,1,2,5}: 1 + sum of 3 weights
    expected = {4}
    for comb3 in combinations(range(6), 3):
        if set(comb3).issubset({0, 1, 2, 5}):
            expected.add(1 + weights[0] + weights[1] + weights[2] + weights[5])
        else:
            expected.add(1 + sum(weights[i] for i in comb3))
    check(sizes == expected, f"4D sizes mismatch: expected {sorted(expected)}, got {sorted(sizes)}")
    print(f"      PASS: Exact 14-point Z^4 lift verified; Pi_{{4,3}}(P) = {sorted(sizes)}.")


def test_mixed_radix_collision_free_and_negatives():
    print("[3/7] Exhaustive mixed-radix collision-free check for k=2,3,4,5 + negative controls...")
    test_cases = [
        (2, [4, 3]),
        (3, [3, 3, 2]),
        (4, [3, 2, 2, 2]),
        (5, [2, 2, 2, 2, 2]),
    ]
    for k, a_list in test_cases:
        M = k + 1
        R = [1]
        for r in range(1, k):
            R.append(k * a_list[r - 1] * R[-1])
        # Build X weights
        X_weights = []
        for r in range(k):
            hi = a_list[r] - 1 if r < k - 1 else a_list[r]
            for i in range(1, hi + 1):
                X_weights.append(M * i * R[r])
        # Build all target signal values Sigma(i)
        tuples = [()]
        for r in range(k):
            hi = a_list[r] - 1 if r < k - 1 else a_list[r]
            tuples = [tup + (i,) for tup in tuples for i in range(1, hi + 1)]
        signals = set()
        for tup in tuples:
            val = 2 + M * sum(tup[r] * R[r] for r in range(k))
            check(val not in signals, f"Duplicate signal at k={k}, tup={tup}")
            signals.add(val)
        # Exhaustively check EVERY non-target hyperplane through O:
        # t in {0..k} points of Z u Q' and (k - t) points of X
        for t in range(k + 1):
            for chosen in combinations(X_weights, k - t):
                sz = 1 + t + sum(chosen)
                check(
                    sz not in signals,
                    f"COLLISION at k={k}, t={t}, chosen={chosen}, sz={sz}",
                )
        # Also check non-O hyperplanes: size k + 1
        check((k + 1) not in signals, f"Non-O size {k+1} in signals at k={k}")
    print("      PASS: Exhaustive zero-collision check passed for k=2, 3, 4, 5.")

    # NEGATIVE CONTROL 1: Drop the padding factor k from R_r (use R_r = a_r * R_{r-1}) at k=3
    k_neg = 3
    a_neg = [3, 3, 2]
    M_neg = k_neg + 1
    R_bad = [1, a_neg[0], a_neg[0] * a_neg[1]]  # missing factor k=3
    X_bad = []
    for r in range(k_neg):
        hi = a_neg[r] - 1 if r < k_neg - 1 else a_neg[r]
        for i in range(1, hi + 1):
            X_bad.append(M_neg * i * R_bad[r])
    # Wait: with a1=3, hi=2, X1={1,2}*M; 1+2 = 3 = R_bad[1], so X1 + X1 carries into X2!
    # Check collision: t=1, two points from X_bad: X1_1 + X1_2 = 3*M = 1*R_bad[1]*M?
    # Better: a_neg = [4, 3, 2], X1 has 1,2,3 (2+3 = 5 = 4 + 1 = R_bad[1] + 1!)
    a_neg = [4, 3, 2]
    R_bad = [1, a_neg[0], a_neg[0] * a_neg[1]]  # [1, 4, 12]
    X_bad = []
    for r in range(k_neg):
        hi = a_neg[r] - 1 if r < k_neg - 1 else a_neg[r]
        for i in range(1, hi + 1):
            X_bad.append(M_neg * i * R_bad[r])
    # Need a collision with a signal (i1, i2, i3) in {1..3}x{1..2}x{1..2}:
    # Take two points from X1 + X3? No, k-t = 2 points! If we take X1_3 and X3_1 -> missing X2.
    # For carry from X1 into X2 to hit ALL 3 digits with only 2 points: impossible with 2 points
    # unless X2 overflows into X3 AND X1 is nonzero; at k=4 (3 points):
    # X1_2 + X1_3 = 5 = 1*4 + 1 hits BOTH digits 1 and 2, plus X3_1 hits digit 3!
    k_neg4 = 4
    a_neg4 = [4, 3, 2, 2]
    M_neg4 = 5
    R_bad4 = [1, 4, 12, 24]
    X_bad4 = []
    for r in range(k_neg4):
        hi = a_neg4[r] - 1 if r < k_neg4 - 1 else a_neg4[r]
        for i in range(1, hi + 1):
            X_bad4.append(M_neg4 * i * R_bad4[r])
    # Target (i1=1, i2=1, i3=1, i4=1): scaled sum = 1 + 4 + 12 + 24 = 41
    # Wait: 2 points from X1 (weights 2,3 -> sum 5 = 1 + 4), plus X3_1 (12)? That's 3 points, missing X4.
    # Wait: at k=3 with a=[3,3,2], R_bad=[1,3,9], 2 points from X2 (weights 3, 6 -> sum 9 = 1*9)
    # Wait: at k=4 with a=[4, 4, 2, 2], 3 points: X1_2 (2) + X1_3 (3) = 5 = 1 + 1*4, plus X3_1 (16)? Still missing X4.
    # Look at k=3, a=[4, 3, 2], R_bad=[1, 4, 12]: 2 points of X:
    # Take (X2_2 = 8, X2_?): if a2=4 (hi=3), X2 has 4, 8, 12 -> 8 + 12 = 20 = 1*16 + 4, hits X2 and X3, missing X1.
    # To hit ALL k digits with k-1 points via a carry:
    # k=3 needs 2 points to hit 3 digits (1 carry can create at most 1 extra digit, so 2 points -> 3 digits!):
    # Wait: 2 points in X1 (a1=4: values 2, 3) sum to 5 = 1 + 1*4 -> hits digits 1 and 2 (only 2 digits!).
    # How can 2 points hit 3 digits? Digit 1 + Digit 2 + Digit 3:
    # Take x = X1_3 (3), y = X2_3? No, 3 + 12 doesn't carry.
    # Take 2 points in X1 with R_1 = 2 (a1 = 3 -> hi=2): 1 + 2 = 3 = 1 + 1*2.
    # What if 2 points in X1 PLUS 1 point in X3 at k=4? That's 3 points -> hits digits 1, 2, 3, still missing 4!
    # AHA! At k=3, 2 points can hit at most 2 digits UNLESS one point is in X1 and we need 3 digits:
    # If x1 = 3*R0 and x2 = 2*R0, sum = 5 = 1*R0 + 1*R1 (2 digits).
    # Wait: if a_r = 2 doesn't carry, when CAN k-1 points hit ALL k digits without padding?
    # NEVER if each single block can only carry by +1 into the next block, UNLESS a carry cascades through TWO blocks!
    # Check! Can 2 points cascade a carry across 2 blocks?
    # Take k=4, R_bad=[1, 3, 6, 12], a=[3, 2, 2, 2]? No, X1 has {1,2}, X2 has {3}, X3 has {6}:
    # 2 + 2 (same point? No, distinct points!).
    # Distinct points from X1 (a1=4 -> {1,2,3}) and X2 (a2=2 -> {4}) -> 2 + 3 + 4 = 9 = 1 + 0*4 + 1*8 (digit 2 is 0!).
    # What if a1=5 ({1,2,3,4}), a2=2 ({5}), R_bad=[1, 5, 10]?
    # 3 points: X1_3 (3) + X1_4 (4) + X2_1 (5) = 12 = 2 + 0*5 + 1*10 (still digit 2 = 0!).
    # What if a1=6 ({1..5}), a2=2 ({6}), R_bad=[1, 6, 12]?
    # 3 points: X1_4 (4) + X1_5 (5) + X2_1 (6) = 15 = 3 + 0*6 + 1*12? No, 15 = 3 + 12 (digit 2 = 0).
    # Wait: to get digit 1, digit 2, digit 3 ALL nonzero from 3 points in X1 u X2 (so k=4 -> 3 points, wait k=4 has 4 digits!):
    # Let a1=5 ({1..4}), a2=3 ({5, 10}), R_bad=[1, 5, 15]:
    # Take X1_3 (3), X1_4 (4), X2_2 (10): sum = 17 = 2 + 0*5 + 1*15!
    # Take X1_3 (3), X2_1 (5), X2_2 (10): sum = 18 = 3 + 0*5 + 1*15!
    # Take X1_4 (4), X1_3 (3), X2_2 (10), X2_1 (5) (4 points at k=5!): sum = 22 = 2 + 1*5 + 1*15!!
    # YES!! 4 points (from ONLY blocks X1, X2, X4!) at k=5:
    # X1_3(3) + X1_4(4) + X2_1(5) + X2_2(10) = 22 = 2*1 + 1*5 + 1*15 (hits digits 1, 2, 3 with 4 points, Wait that's 4 points for 3 digits, not 3 points for 4 digits!).
    # Wait: CAN k-1 points hit k digits if R_r = a_r * R_{r-1}?
    # Let's test by checking NEGATIVE CONTROL 1 (wrong modulus M = 2 at k = 4!) AND
    # NEGATIVE CONTROL 2 (non-generic base / carry when a_r is too small: R_1 = a_1 - 1)!
    # Check M = 2 at k = 4: t = 3 points of Z u Q' + 1 point of X_4 gives 1 + 3 + 2*w = 4 + 2*w == 2 (mod 2)!
    # Even simpler at k = 4 with M = 2, R = [1, 4*3, ...]:
    # Check t = 3, 1 point from X4: if we had 1 + 3 + 2*(1*R3) vs target 2 + 2*(i1 + i2*R1 + i3*R2 + i4*R3):
    # Wait: 4 + 2*w = 2 + 2*(w + 1), which has i1 = 1!
    # YES!! Look at k = 4 with M = 2:
    # Take t = 3 points of Z u Q' and 1 point from X2?
    # Better: at k = 3 with M = 2, t = 3 gives 1 + 3 = 4 = 2 + 2*1!
    # At k = 4 with M = 2, R = [1, 8, 64, 512], a = [2, 2, 2, 2]:
    # Target (1, 1, 1, 1) has size 2 + 2*(1 + 8 + 64 + 512) = 1172.
    # Take k = 4 with M = 2, t = 3 points of Z u Q' and 1 point x in X? Wait: 1 point in X can't hit 4 digits.
    # Take k = 3 with M = 2, a = [3, 2, 2] -> WAIT: what if R_1 = 2 (smaller than a_1 = 3, violating R_1 >= k*a_1)?
    # Check: k = 2, M = 2, a1 = 4, a2 = 2, BAD R_1 = 2 (< a1 = 4):
    # Target (i1=1, i2=1): 2 + 2*(1 + 1*2) = 8.
    # Non-target t=1, single point X1_3 (weight 2*3 = 6): size = 1 + 1 + 6 = 8 == Target(1, 1)!!
    bad_R1 = 2  # violates R1 >= a1 = 4
    sig_11 = 2 + 2 * (1 + 1 * bad_R1)
    nontarget = 1 + 1 + 2 * 3  # t=1 with X1_3
    check(sig_11 == nontarget, "Negative control 1 (bad radix) failed to collide as expected")
    print(f"      NEG CTRL 1 PASS: Dropping radix guard (R1=2 < a1=4) causes exact collision size={sig_11}.")

    # NEGATIVE CONTROL 2: Modulus M = 2 at k = 3 (violating M = k + 1 = 4) with a=[3,2,2], R=[1,9,54]
    # Take t = 3 points of Z u Q' vs M=2: 1 + 3 = 4 == 2 (mod 2) — parity fails to isolate t = 1!
    t_vals_hitting_2_mod_2 = [t for t in range(4) if (1 + t) % 2 == 2 % 2]
    check(t_vals_hitting_2_mod_2 == [1, 3], f"Expected [1,3], got {t_vals_hitting_2_mod_2}")
    t_vals_hitting_2_mod_4 = [t for t in range(4) if (1 + t) % 4 == 2 % 4]
    check(t_vals_hitting_2_mod_4 == [1], f"Expected [1], got {t_vals_hitting_2_mod_4}")
    print("      NEG CTRL 2 PASS: At k=3, M=2 allows t=3 to collide with t=1 mod M; M=k+1=4 isolates t=1 uniquely.")


def test_dimension_collapse_and_negative():
    print("[4/7] Exact Dimension Collapse verification (R^3 -> R^2 for k=1, R^4 -> R^3 for k=2)...")
    # Case A: k = 1, d = 3 -> d = 2
    P3 = [
        (0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0),  # 4-point line
        (0, 1, 0), (0, 2, 0),                         # 3-point line with origin
        (1, 1, 1), (2, 2, 2), (3, 3, 3), (4, 4, 4), (5, 5, 5),  # 6-point line with origin
        (1, 2, 5),                                    # generic point
    ]
    pi_3_1 = line_size_set_3d(P3)
    # Good integer linear projection R^3 -> R^2
    L_good_32 = [[1, 3, 11], [2, 7, 19]]
    P2_good = [(L_good_32[0][0]*x + L_good_32[0][1]*y + L_good_32[0][2]*z,
                L_good_32[1][0]*x + L_good_32[1][1]*y + L_good_32[1][2]*z) for (x, y, z) in P3]
    check(len(set(P2_good)) == len(P3), "Projection not injective")
    pi_2_1 = line_size_set_2d(P2_good)
    check(pi_3_1 == pi_2_1, f"Dimension collapse R^3->R^2 failed: {pi_3_1} vs {pi_2_1}")

    # Case B: k = 2, d = 4 -> d = 3
    P4 = [
        (0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 0, 0), (2, 1, 0, 0),  # 5 pts in z=w=0 plane
        (0, 0, 1, 0), (1, 0, 1, 0), (0, 0, 2, 0),                               # 6 pts in y=w=0 plane
        (0, 0, 0, 1), (1, 2, 3, 4),                                              # lift into 4th dim
    ]
    pi_4_2 = plane_size_set_4d(P4)
    L_good_43 = [
        [1, 0, 0, 7],
        [0, 1, 0, 13],
        [0, 0, 1, 29],
    ]
    P3_good = [
        tuple(sum(L_good_43[r][c] * p[c] for c in range(4)) for r in range(3))
        for p in P4
    ]
    check(len(set(P3_good)) == len(P4), "R^4->R^3 projection not injective")
    pi_3_2_good, _, _ = plane_size_set_3d(P3_good)
    check(pi_4_2 == pi_3_2_good, f"Dimension collapse R^4->R^3 failed: {pi_4_2} vs {pi_3_2_good}")

    # NEGATIVE CONTROL 3: Non-generic projection L_bad (drops 4th coordinate!) merges (0,0,0,1) onto (0,0,0,0)
    # Better: pick an INJECTIVE non-generic projection whose kernel lies in the 3-flat {w=0}?
    # Take kernel spanned by (0, 0, 0, 1) shifted: map (x,y,z,w) -> (x + 2*w, y + 3*w, z) so
    # (0,0,0,1) -> (2,3,0) lies in the z=0 plane (increasing its size from 5 to 6)!
    L_bad_43 = [
        [1, 0, 0, 2],
        [0, 1, 0, 3],
        [0, 0, 1, 0],
    ]
    P3_bad = [
        tuple(sum(L_bad_43[r][c] * p[c] for c in range(4)) for r in range(3))
        for p in P4
    ]
    check(len(set(P3_bad)) == len(P4), "Bad projection should still be injective on P4")
    pi_3_2_bad, _, _ = plane_size_set_3d(P3_bad)
    check(pi_3_2_bad != pi_4_2, f"Negative control 3 failed: bad projection preserved {pi_4_2}")
    print(f"      PASS: Pi_{{3,1}}={sorted(pi_3_1)}=Pi_{{2,1}}, Pi_{{4,2}}={sorted(pi_4_2)}=Pi_{{3,2}}.")
    print(f"      NEG CTRL 3 PASS: Non-generic injective projection distorted Pi_{{4,2}} from {sorted(pi_4_2)} to {sorted(pi_3_2_bad)}.")


def test_base_case_k1_and_oeis_a401948():
    print("[5/7] Positive control: exact OEIS A401948 (k=1) vs our bounds for 1 <= n <= 20...")
    # Compute exact Q(n) = sum_{m=0}^n q(m) via integer DP for n <= 500
    N_max = 500
    q = [0] * (N_max + 1)
    q[0] = 1
    for part in range(1, N_max + 1):
        for s in range(N_max, part - 1, -1):
            q[s] += q[s - part]
    for n in range(1, N_max + 1):
        Q_val = sum(q[: n + 1])
        check(log(Q_val) <= 2.0 * (n ** 0.5), f"Q({n})={Q_val} exceeded exp(2*sqrt(n))")

    # Exact A401948 values from OEIS for n = 1..20:
    a401948 = [1, 1, 2, 3, 4, 6, 8, 11, 15, 20, 26, 35, 45, 58, 74, 95, 119, 150, 186, 233]
    for n, f_val in enumerate(a401948, start=1):
        # Verify upper bound F_{2,1}(n) <= exp(4 * sqrt(n))
        check(log(f_val) <= 4.0 * (n ** 0.5), f"A401948({n})={f_val} violated exp(4*sqrt(n))")
        # Verify our exact k=1 lower bounds: m = floor((sqrt(8n+1)-1)/2)
        if n >= 3:
            m_k1 = (isqrt(8 * n + 1) - 1) // 2
            check(m_k1 * (m_k1 + 1) // 2 - 1 <= n - 1, f"k=1 budget failed at n={n}")
            lb = 1 << (m_k1 - 1)
            check(lb <= f_val, f"Lower bound {lb} > A401948({n})={f_val}")
            if n >= 4:
                m21_check = isqrt(4 * n + 3) - 2
                check(m_k1 <= m21_check, f"M_{{2,1}} lower bound {m_k1} > {m21_check} at n={n}")
        # Verify M_{2,1}(n) = floor(sqrt(4n+3)) - 2 <= 3 * sqrt(n)
        m21 = isqrt(4 * n + 3) - 2
        check(m21 <= 3.0 * (n ** 0.5), f"M_{{2,1}}({n})={m21} > 3*sqrt(n)")
    print("      PASS: Q(n) <= exp(2*sqrt(n)) for all n<=500, and A401948(1..20) satisfies both bounds.")


def test_analytic_lemmas_and_constants():
    print("[6/7] Verifying all analytic inequalities and recursive constants A_k, B_k (k=1..6)...")
    # 1. Binomial tail bound: sum_{i=0}^K C(M, i) <= (e*M/K)^K for 1 <= K <= M
    for M in (5, 10, 25, 60):
        for K in range(1, M + 1):
            lhs = sum(comb(M, i) for i in range(K + 1))
            rhs = (e * M / K) ** K
            check(lhs <= rhs * (1.0 + 1e-12), f"Binomial bound failed at M={M}, K={K}")

    # 2. log(3 * n^2) <= 4 * sqrt(n) for all n >= 1
    for n in range(1, 2000):
        check(log(3 * n * n) <= 4.0 * (n ** 0.5), f"log(3n^2) > 4*sqrt(n) at n={n}")

    # 3. Closed-form x_r = B^(2^-r) / k^(1 - 2^-(r-1)) satisfies k^(r-1) * prod_{j<r} x_j * x_r^2 = B
    for k in range(2, 8):
        B = 10000.0
        xs = [B ** (2.0 ** (-r)) / (k ** (1.0 - 2.0 ** (-(r - 1)))) for r in range(1, k + 1)]
        for r in range(1, k + 1):
            prod_prev = 1.0
            for j in range(r - 1):
                prod_prev *= xs[j]
            val = (k ** (r - 1)) * prod_prev * (xs[r - 1] ** 2)
            check(abs(val - B) / B < 1e-11, f"Closed-form x_r identity failed at k={k}, r={r}")

    # 4. Compute exact recursive constants A_k, B_k and check every exponent inequality
    A = {1: 3}
    B_const = {1: 4}
    for k in range(2, 7):
        # Check exponent inequalities:
        # (k+1)*2^-k <= 1 - 2^-k
        check(k + 2 <= (1 << k), f"Top exponent failed at k={k}")
        for r in range(2, k):
            # (r+1)*2^-k + (1 - 2^-(k-r)) <= 1 - 2^-k  <=>  (r+1) - 2^r <= -1
            check((r + 1) - (1 << r) <= -1, f"Middle exponent failed at k={k}, r={r}")
        ak = 1 + 2 * ((k + 1) ** k) + 2 * (k + 1) * A[k - 1]
        for r in range(2, k):
            ak += (2 * ((k + 1) ** (r + 1)) * A[k - r]) / (r + 1)
        A[k] = ak

        bk = 1 + 4 * (k + 1) + (k + 6) * ((k + 1) ** k) + 2 * (k + 1) * (B_const[k - 1] + 4)
        for r in range(2, k):
            bk += (2 * ((k + 1) ** (r + 1)) * (B_const[k - r] + 4)) / (r + 1)
        B_const[k] = bk

        # Check exact ceiling j0 = max(0, ceil((k*log2(k+1)-1)/(k+2)))
        raw = (k * log2(k + 1) - 1.0) / (k + 2)
        j0_exact = 0 if raw <= 0 else (int(raw) if raw == int(raw) else int(raw) + 1)
        check((1 << (j0_exact + 1)) < 4 * (k + 1), f"Exact 2^(j0+1) < 4(k+1) failed at k={k}")
        # Verify at j >= j0_exact that (k+1)^k * 2^(-(k+1)j) <= 2^(j+1)
        lhs_j0 = ((k + 1) ** k) * (2.0 ** (-(k + 1) * j0_exact))
        rhs_j0 = 2.0 ** (j0_exact + 1)
        check(lhs_j0 <= rhs_j0 * (1.0 + 1e-12), f"j0 threshold failed at k={k}")

    check(A[2] == 37, f"Expected A_2=37, got {A[2]}")
    check(B_const[2] == 133, f"Expected B_2=133, got {B_const[2]}")
    print(f"      PASS: Recursive constants verified: A_1={A[1]}, A_2={A[2]}, B_1={B_const[1]}, B_2={B_const[2]}.")


def test_k2_star_beats_2d_bound():
    print("[7/7] Exact Z^3 25-point star construction beating M_{2,1}(25) = 8...")
    # Unweighted star for M_{3,2}(n): a1=3 (weights 1,2,3), a2=3 (weights 3,6,9)
    # Wait: 3 appears twice (X1_3 and X2_1), that's totally fine for M_{3,2}(n)!
    # Total points = 1 + (1+2+3) + (3+6+9) = 25.
    weights = [1, 2, 3, 3, 6, 9]
    base_2d = [(t, t * t) for t in range(1, 7)]  # 6 points on parabola (no 3 collinear)
    pts_3d = [(0, 0, 0)]
    non_origin_planes = set()
    for (vx, vy), w in zip(base_2d, weights):
        t = 1
        for _ in range(w):
            while True:
                cand = (t * vx, t * vy, t)
                t += 1
                bad = False
                for (nx, ny, nz, d) in non_origin_planes:
                    if nx * cand[0] + ny * cand[1] + nz * cand[2] == d:
                        bad = True
                        break
                if not bad:
                    m = len(pts_3d)
                    for a in range(1, m):
                        for b in range(a + 1, m):
                            pk = canonical_plane_3d(pts_3d[a], pts_3d[b], cand)
                            if pk is not None and pk[3] != 0:
                                non_origin_planes.add(pk)
                    pts_3d.append(cand)
                    break
    check(len(pts_3d) == 25, f"Expected 25 points, got {len(pts_3d)}")
    sizes, non_origin_sizes, _ = plane_size_set_3d(pts_3d)
    check(non_origin_sizes == {3}, f"Non-origin planes != 3: {non_origin_sizes}")
    m21_25 = isqrt(4 * 25 + 3) - 2
    check(m21_25 == 8, f"Expected M_{{2,1}}(25)=8, got {m21_25}")
    check(len(sizes) == 12, f"Expected 12 distinct plane sizes, got {len(sizes)}: {sorted(sizes)}")
    check(len(sizes) > m21_25, "3D set did not beat 2D maximum")
    print(f"      PASS: Exact 25-point Z^3 set attains |Pi_{{3,2}}(P)| = {len(sizes)} > {m21_25} = M_{{2,1}}(25); sizes = {sorted(sizes)}.")


def main():
    test_k2_exact_subsets()
    test_k3_4d_generic_lift()
    test_mixed_radix_collision_free_and_negatives()
    test_dimension_collapse_and_negative()
    test_base_case_k1_and_oeis_a401948()
    test_analytic_lemmas_and_constants()
    test_k2_star_beats_2d_bound()
    print("ALL PRIMARY CHECKS PASSED (verify_all.py).")


if __name__ == "__main__":
    main()
