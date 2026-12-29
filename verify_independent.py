#!/usr/bin/env python3
"""
Independent verification script for Erdős Problem #607 (higher-dimensional
k-flat and hyperplane size sets in R^d).

Uses PURE Python 3 standard library only and ZERO assert statements.
Independently re-implements affine incidence geometry via exact Fraction
Gaussian elimination (no cross-product/Bareiss code shared with verify_all.py),
checks the Lemma 3 projection bijection directly, verifies asymptotic exponent
sharpness, and includes positive and negative controls.
"""

from fractions import Fraction
from itertools import combinations
from math import floor, isqrt, log
import sys


def require(cond, msg):
    if not cond:
        raise SystemExit(f"INDEPENDENT CHECK FAILED: {msg}")


# ---------------------------------------------------------------------------
# Independent exact Fraction linear algebra (Gaussian elimination)
# ---------------------------------------------------------------------------

def rref_rank(matrix):
    """Exact rank of a matrix of Fractions via Gaussian elimination."""
    if not matrix or not matrix[0]:
        return 0
    rows = [list(row) for row in matrix]
    nrows = len(rows)
    ncols = len(rows[0])
    r = 0
    for c in range(ncols):
        pivot = -1
        for i in range(r, nrows):
            if rows[i][c] != 0:
                pivot = i
                break
        if pivot == -1:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [rows[i][j] - factor * rows[r][j] for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def nullspace_basis_1d(vectors):
    """Given d-1 linearly independent vectors in Q^d, return normalized normal vector in Q^d
    orthogonal to all of them (canonical first nonzero entry = 1)."""
    d = len(vectors[0])
    rows = [[Fraction(x) for x in v] for v in vectors]
    nrows = len(rows)
    pivot_cols = []
    r = 0
    for c in range(d):
        piv = -1
        for i in range(r, nrows):
            if rows[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [rows[i][j] - fac * rows[r][j] for j in range(d)]
        pivot_cols.append(c)
        r += 1
    if r != d - 1:
        return None
    free_cols = [c for c in range(d) if c not in pivot_cols]
    require(len(free_cols) == 1, "Expected 1D nullspace")
    fc = free_cols[0]
    vec = [Fraction(0)] * d
    vec[fc] = Fraction(1)
    for row_idx, pc in enumerate(pivot_cols):
        vec[pc] = -rows[row_idx][fc]
    # Canonicalize: divide by first nonzero coordinate
    for x in vec:
        if x != 0:
            vec = [v / x for v in vec]
            break
    return tuple(vec)


def spanned_hyperplanes_fraction(points):
    """Compute exact spanned (d-1)-flat size set for points in Q^d via Fraction nullspaces."""
    n = len(points)
    d = len(points[0])
    qpts = [tuple(Fraction(x) for x in p) for p in points]
    hplanes = {}
    for idxs in combinations(range(n), d):
        p0 = qpts[idxs[0]]
        diffs = [
            [qpts[idx][c] - p0[c] for c in range(d)]
            for idx in idxs[1:]
        ]
        normal = nullspace_basis_1d(diffs)
        if normal is None:
            continue
        offset = sum(normal[c] * p0[c] for c in range(d))
        key = (normal, offset)
        s = hplanes.get(key)
        if s is None:
            hplanes[key] = set(idxs)
        else:
            s.update(idxs)
    return {len(s) for s in hplanes.values()}, hplanes


# ---------------------------------------------------------------------------
# Independent construction (cubic moment curve in Q^2, rational ray lifts)
# ---------------------------------------------------------------------------

def independent_k2_construction(a1, a2, subset_S, target_n, perturb_signal=False):
    """Independent realization of k=2 construction using points (t, t^3) in z=1
    and fractional ray lifts t = 1 + m/7.
    If perturb_signal=True and subset_S is nonempty, shifts the first signal point
    slightly off its target line L_{i,j} (for negative control)."""
    # Use (t, t^3) for t = 1..(a1-1+a2): note any 3 points on y=x^3 with positive t
    # have Vandermonde-like determinant (t2-t1)(t3-t1)(t3-t2)(t1+t2+t3) > 0, so no 3 collinear!
    X1 = [(Fraction(t), Fraction(t ** 3)) for t in range(1, a1)]
    X2 = [(Fraction(t), Fraction(t ** 3)) for t in range(a1, a1 + a2)]

    base = []
    for i, pt in enumerate(X1, start=1):
        base.append((pt[0], pt[1], 2 * i))
    for j, pt in enumerate(X2, start=1):
        base.append((pt[0], pt[1], 2 * j * a1))

    pts2 = [(p[0], p[1]) for p in base]

    def line_eq_2d(p, q):
        dx = q[0] - p[0]
        dy = q[1] - p[1]
        if dx == 0 and dy == 0:
            return None
        normal = nullspace_basis_1d([[dx, dy]])
        off = normal[0] * p[0] + normal[1] * p[1]
        return (normal, off)

    def all_lines(plist):
        out = set()
        for a, b in combinations(range(len(plist)), 2):
            eq = line_eq_2d(plist[a], plist[b])
            if eq is not None:
                out.add(eq)
        return out

    for idx_s, (i, j) in enumerate(sorted(subset_S)):
        p = X1[i - 1]
        q = X2[j - 1]
        tgt = line_eq_2d(p, q)
        forb = all_lines(pts2) - {tgt}
        chosen = None
        for num in range(1, 500):
            lam = Fraction(num, 3)
            if lam == 0 or lam == 1:
                continue
            cand = (p[0] + lam * (q[0] - p[0]), p[1] + lam * (q[1] - p[1]))
            if perturb_signal and idx_s == 0:
                # Deliberately perturb off the target line!
                cand = (cand[0], cand[1] + Fraction(1, 11))
                forb_check = all_lines(pts2)  # avoid ALL lines including target
            else:
                forb_check = forb
            if cand in pts2:
                continue
            if all(n[0] * cand[0] + n[1] * cand[1] != off for (n, off) in forb_check):
                chosen = cand
                break
        require(chosen is not None, f"Could not place signal point {(i, j)}")
        pts2.append(chosen)
        base.append((chosen[0], chosen[1], 1))

    used = 1 + sum(w for (_, _, w) in base)
    require(used <= target_n, f"Used {used} > target_n {target_n}")
    for q_idx in range(target_n - used):
        forb = all_lines(pts2)
        t_val = 50 + q_idx
        while True:
            cand = (Fraction(t_val), Fraction(t_val ** 3 + 5))
            t_val += 1
            if cand not in pts2 and all(n[0] * cand[0] + n[1] * cand[1] != off for (n, off) in forb):
                pts2.append(cand)
                base.append((cand[0], cand[1], 1))
                break

    # Lift to Q^3 avoiding all non-origin planes
    pts3 = [(Fraction(0), Fraction(0), Fraction(0))]
    non_origin = set()
    for (vx, vy, w) in base:
        step = 1
        for _ in range(w):
            while True:
                t = Fraction(step, 2)
                step += 1
                cand = (t * vx, t * vy, t)
                if any(
                    n[0] * cand[0] + n[1] * cand[1] + n[2] * cand[2] == off
                    for (n, off) in non_origin
                ):
                    continue
                m = len(pts3)
                for a in range(1, m):
                    for b in range(a + 1, m):
                        p0, p1 = pts3[a], pts3[b]
                        normal = nullspace_basis_1d([
                            [p1[c] - p0[c] for c in range(3)],
                            [cand[c] - p0[c] for c in range(3)],
                        ])
                        if normal is not None:
                            off = sum(normal[c] * p0[c] for c in range(3))
                            if off != 0:
                                non_origin.add((normal, off))
                pts3.append(cand)
                break
    return pts3


# ---------------------------------------------------------------------------
# Independent verification suites
# ---------------------------------------------------------------------------

def test_independent_k2_and_perturbation_negative():
    print("[1/5] Independent Fraction-Gaussian check of all 16 subsets at (a1=3, a2=2, n=29)...")
    a1, a2, n = 3, 2, 29
    I_grid = [(i, j) for i in range(1, a1) for j in range(1, a2 + 1)]
    sig_map = {(i, j): 2 + 2 * i + 2 * j * a1 for (i, j) in I_grid}
    sig_all = set(sig_map.values())

    profiles = {}
    for mask in range(1 << len(I_grid)):
        S = [I_grid[b] for b in range(len(I_grid)) if (mask >> b) & 1]
        P = independent_k2_construction(a1, a2, S, n, perturb_signal=False)
        sizes, hplanes = spanned_hyperplanes_fraction(P)
        # Check non-origin planes all have size 3
        for (normal, off), idxs in hplanes.items():
            if off != 0:
                require(len(idxs) == 3, f"Non-origin plane size {len(idxs)} != 3")
        got_sig = sizes & sig_all
        want_sig = {sig_map[ij] for ij in S}
        require(got_sig == want_sig, f"Signal mismatch for S={S}: {got_sig} != {want_sig}")
        key = frozenset(sizes)
        require(key not in profiles, f"Duplicate profile for S={S} and {profiles.get(key)}")
        profiles[key] = S
    require(len(profiles) == 16, f"Expected 16 distinct profiles, got {len(profiles)}")
    print("      PASS: All 16 subsets independently verified with exact Fraction Gaussian elimination.")

    # NEGATIVE CONTROL 1: Perturb signal point (1, 1) off L_{1,1}
    S_test = [(1, 1), (2, 2)]
    P_pert = independent_k2_construction(a1, a2, S_test, n, perturb_signal=True)
    sizes_pert, _ = spanned_hyperplanes_fraction(P_pert)
    got_pert = sizes_pert & sig_all
    require(sig_map[(1, 1)] not in got_pert, "Perturbed signal point should not realize Sigma(1,1)")
    require(sig_map[(2, 2)] in got_pert, "Unperturbed signal point (2,2) should still realize Sigma(2,2)")
    print(f"      NEG CTRL 1 PASS: Perturbing z_(1,1) off L_(1,1) removed Sigma(1,1)={sig_map[(1,1)]} while keeping Sigma(2,2)={sig_map[(2,2)]}.")


def test_lemma3_projection_bijection():
    print("[2/5] Independent exact verification of Lemma 3 projection bijection (k=2, r=1)...")
    # Construct a 3D point set P with a rich line F = z-axis containing 4 points,
    # plus 11 points off F grouped into 2-flats through F (some sharing a 2-flat, some not).
    F_pts = [(0, 0, 0), (0, 0, 1), (0, 0, 2), (0, 0, 5)]  # 4 points on z-axis
    off_pts = [
        # 2-flat y = 0 (3 points off F)
        (1, 0, 0), (2, 0, 3), (3, 0, 7),
        # 2-flat x = 0 (2 points off F)
        (0, 1, 1), (0, 4, 2),
        # 2-flat y = x (4 points off F)
        (1, 1, 0), (2, 2, 1), (3, 3, 4), (5, 5, 9),
        # 2-flat y = 2x (1 point off F)
        (1, 2, 3),
        # 2-flat y = -x (1 point off F)
        (2, -2, 6),
    ]
    P = F_pts + off_pts
    qP = [tuple(Fraction(x) for x in p) for p in P]
    _, hplanes = spanned_hyperplanes_fraction(qP)

    # Extract S(P, F): sizes of spanned planes containing all 4 points of F (indices 0,1,2,3)
    S_PF = set()
    for (_n, _off), idxs in hplanes.items():
        if {0, 1, 2, 3}.issubset(idxs):
            S_PF.add(len(idxs))

    # Build projected set Q in V = {z = 0} ~= Q^2 by Lemma 3:
    # O = (0, 0), plus w(L) generic points on each line L through O in Q^2.
    # Lines through O correspond to ratios (x : y) of off_pts!
    ray_weights = {}
    for (x, y, _z) in off_pts:
        # Canonical direction of line through O in Q^2
        normal = nullspace_basis_1d([[x, y]])
        ray_weights[normal] = ray_weights.get(normal, 0) + 1

    Q = [(Fraction(0), Fraction(0))]
    non_origin_lines_2d = set()
    for normal, w in ray_weights.items():
        # Direction vector perpendicular to normal = (a, b) is (-b, a)
        dx, dy = -normal[1], normal[0]
        step = 1
        for _ in range(w):
            while True:
                t = Fraction(step, 1)
                step += 1
                cand = (t * dx, t * dy)
                if cand in Q:
                    continue
                if any(ln[0] * cand[0] + ln[1] * cand[1] == loff for (ln, loff) in non_origin_lines_2d):
                    continue
                for prev in Q[1:]:
                    ln = nullspace_basis_1d([[cand[0] - prev[0], cand[1] - prev[1]]])
                    if ln is not None:
                        loff = ln[0] * prev[0] + ln[1] * prev[1]
                        if loff != 0:
                            non_origin_lines_2d.add((ln, loff))
                Q.append(cand)
                break

    pi_Q, _ = spanned_hyperplanes_fraction(Q)
    m_F = len(F_pts)  # 4
    # Lemma 2 claims: S(P, F) \ {m_F + 1} == {s + m_F - 1 : s in Pi(Q)} \ {m_F + 1}
    # (Here k - r = 1, so exceptional size in Q is k - r + 1 = 2, shifted to m_F + 1 = 5.)
    lhs = S_PF - {m_F + 1}
    rhs = {s + m_F - 1 for s in pi_Q} - {m_F + 1}
    require(lhs == rhs, f"Lemma 2 bijection mismatch: lhs={lhs}, rhs={rhs}")
    require(len(S_PF) <= len(pi_Q) + 1, "Cardinality bound failed")
    print(f"      PASS: S(P, F)={sorted(S_PF)}, shifted Pi_{{2,1}}(Q)={sorted(s + m_F - 1 for s in pi_Q)}, exact match off m_F+1={m_F+1}.")


def test_k2_star_exceeds_planar_bound_independently():
    print("[3/5] Independent check of M_{3,2}(25) >= 12 > 8 = M_{2,1}(25) via Fraction rank...")
    weights = [1, 2, 3, 3, 6, 9]
    base = [(Fraction(t), Fraction(t ** 3)) for t in range(1, 7)]
    pts = [(Fraction(0), Fraction(0), Fraction(0))]
    non_origin = set()
    for (vx, vy), w in zip(base, weights):
        step = 1
        for _ in range(w):
            while True:
                t = Fraction(step, 3)
                step += 1
                cand = (t * vx, t * vy, t)
                if any(
                    n[0] * cand[0] + n[1] * cand[1] + n[2] * cand[2] == off
                    for (n, off) in non_origin
                ):
                    continue
                m = len(pts)
                for a in range(1, m):
                    for b in range(a + 1, m):
                        p0, p1 = pts[a], pts[b]
                        normal = nullspace_basis_1d([
                            [p1[c] - p0[c] for c in range(3)],
                            [cand[c] - p0[c] for c in range(3)],
                        ])
                        if normal is not None:
                            off = sum(normal[c] * p0[c] for c in range(3))
                            if off != 0:
                                non_origin.add((normal, off))
                pts.append(cand)
                break
    sizes, _ = spanned_hyperplanes_fraction(pts)
    require(len(pts) == 25, "Expected 25 points")
    require(len(sizes) == 12, f"Expected 12 sizes, got {len(sizes)}: {sorted(sizes)}")
    print(f"      PASS: Independently verified |Pi_{{3,2}}(P)| = 12 > 8 = M_{{2,1}}(25) on 25 rational points.")


def test_asymptotic_constants_and_exponent_sharpness():
    print("[4/5] Verifying k=2 asymptotic constants & falsifying sub-optimal exponents (negative control)...")
    # For k=2 parity construction, budget N_max(a1, a2) = 1 + (a1-1)*a1 + a1*a2*(a2+1) + (a1-1)*a2
    # Optimal scaling: a1 = floor(sqrt(1/3 * n)), a2 = floor((4/3 * n)^(1/4) / sqrt(2))?
    # Recall: a1^2 + a1*a2^2 <= n with a1 = sqrt(1/3) * n^(1/2) gives a1^2 = n/3, a1*a2^2 = 2n/3,
    # so a2 = sqrt((2n/3)/a1) = (4/3)^(1/4) * n^(1/4), product a1*a2 = (4/27)^(1/4) * n^(3/4) ~ 0.620403 n^(3/4).
    target_coeff = (4.0 / 27.0) ** 0.25
    ratios = []
    for exp10 in (4, 6, 8, 10, 12):
        n = 10 ** exp10
        a1 = max(2, int((n / 3.0) ** 0.5) - 2)
        # Choose largest a2 with N_max(a1, a2) <= n
        # Solve a1*a2^2 + (2*a1 - 1)*a2 + (1 + a1*(a1-1) - n) <= 0
        rem = n - 1 - a1 * (a1 - 1)
        a2 = max(1, int((rem / a1) ** 0.5) - 2)
        while 1 + (a1 - 1) * a1 + a1 * (a2 + 1) * (a2 + 2) + (a1 - 1) * (a2 + 1) <= n:
            a2 += 1
        used = 1 + (a1 - 1) * a1 + a1 * a2 * (a2 + 1) + (a1 - 1) * a2
        require(used <= n, f"Budget overflow at n=10^{exp10}")
        card_I = (a1 - 1) * a2
        ratio = card_I / (n ** 0.75)
        ratios.append(ratio)
    require(ratios[-1] > 0.619 and ratios[-1] < target_coeff + 1e-6, f"Unexpected ratio {ratios[-1]}")
    # NEGATIVE CONTROL 2: False exponent beta_false = 0.74 < 0.75 must be violated
    n_big = 10 ** 12
    ratio_false = ratios[-1] * (n_big ** 0.01)
    require(ratio_false > 0.8, f"Expected blowup vs n^0.74, got {ratio_false}")
    # Even stronger: check strict growth from 10^4 to 10^12 against n^0.74
    vals_vs_false = [r * ((10 ** e10) ** 0.01) for r, e10 in zip(ratios, (4, 6, 8, 10, 12))]
    require(vals_vs_false[-1] > 1.2 * vals_vs_false[0], "Failed to show divergence against false exponent 0.74")
    print(f"      PASS: |I|/n^(3/4) converges to (4/27)^(1/4)={target_coeff:.6f} (at n=10^12: {ratios[-1]:.6f}).")
    print(f"      NEG CTRL 2 PASS: Against false exponent 0.74, |I|/n^0.74 grows from {vals_vs_false[0]:.4f} to {vals_vs_false[-1]:.4f}.")


def test_all_k_exponent_recurrence():
    print("[5/5] Verifying exact dyadic exponent recurrence beta_k = 1 - 2^-k for 1 <= k <= 20...")
    for k in range(1, 21):
        beta_k = Fraction(1) - Fraction(1, 1 << k)
        one_minus = Fraction(1, 1 << k)
        if k >= 2:
            # r = 1 term: 1 * (1 - beta_k) + beta_{k-1} == beta_k
            beta_km1 = Fraction(1) - Fraction(1, 1 << (k - 1))
            require(one_minus + beta_km1 == beta_k, f"r=1 mismatch at k={k}")
            # 2 <= r <= k-1: (r+1)*(1 - beta_k) + beta_{k-r} <= beta_k (equality iff r=2)
            for r in range(2, k):
                beta_kmr = Fraction(1) - Fraction(1, 1 << (k - r))
                val = (r + 1) * one_minus + beta_kmr
                if r == 2:
                    require(val == beta_k, f"r=2 should equal beta_k at k={k}")
                else:
                    require(val < beta_k, f"r={r} should be < beta_k at k={k}")
            # r = k term: (k+1)*(1 - beta_k) <= beta_k (equality iff k=2)
            top = (k + 1) * one_minus
            if k == 2:
                require(top == beta_k, "k=2 top term should equal 3/4")
            else:
                require(top < beta_k, f"k={k} top term should be < beta_k")
    print("      PASS: Exact Fraction recurrence holds for all 1 <= k <= 20 (sharp at r=1 and r=2).")


def main():
    test_independent_k2_and_perturbation_negative()
    test_lemma3_projection_bijection()
    test_k2_star_exceeds_planar_bound_independently()
    test_asymptotic_constants_and_exponent_sharpness()
    test_all_k_exponent_recurrence()
    print("ALL INDEPENDENT CHECKS PASSED (verify_independent.py).")


if __name__ == "__main__":
    main()
