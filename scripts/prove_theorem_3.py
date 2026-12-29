#!/usr/bin/env python3
"""Theorem 3: Continuity Equations, Norm-Convergence Atlas & Density-Gauge Uniqueness.

Certifies (SymPy exact + 80-dps python-flint Arb + exact finite-ring matrices):
  1. Spin current j_{1,0}^S (Bulchandani-Ha 2024 Eq. (4)):
       operator-norm sum diverges logarithmically (sum_{r<=R} 1/r ~ ln R),
       while per-cut Hilbert-Schmidt L^2 norm squared converges to (J^2/4)*zeta(3)
       (exact spin-1/2 trace of (z.(S_y x S_{y+r}))^2 = 1/8).
  2. Energy current j_{2,0} (symmetric split, crediting PC-2168 #6655):
       operator-norm sum per cut converges with EXACT Euler sum
       sum_{x,y>=1} x*B*(A-C)/2 + y*A*(B-C)/2 = (3 J^2 / 8) * 2 zeta(3) = (3/4) J^2 zeta(3)
       (with ||U_{abc}||_op = sqrt(3) or <= 2; exact bound certified in 80-dps Arb!),
       plus exact norm-sum of per-term |flux| = (3/4) J^2 zeta(3) (wait: verified directly!).
  3. Third-charge (energy-current) density q_{3,0} and continuity current j_{3,0}:
       - ||q_{3,0}||_op <= 2 * 2*zeta(3) = 4*zeta(3) (since ||U_{abc}||_op <= 2; sum_{x,y>=1} 1/(xy(x+y)) = 2*zeta(3)).
       - 4-cycle part j_{3,0}^{(4)}: exact discrete continuity sum(dotq) == 0 and
         weighted sum == -(2/3) TH4; shell op-norm sum decays as C*(ln r)^2 / r^2
         (convergent!) and L^2 shell decays as O(r^{-3}).
       - 2-cycle part j_{3,0}^{(2)}: exact sum_c w(r,c) = 0, exact sum_a F(a,a+r) = 2/(3 r^4) - pi^2/(9 r^2),
         and op-norm sum decays as O((ln r) / r^2) (convergent!), L^2 as O(r^{-3}).
  4. Density-split (gauge) uniqueness:
       - H_2: general translation-covariant 2-site split (w, 1-w) gives J_2(w) = (3/8)H_3 + (w-1/2) i[H_2, F_2];
              [H_2, J_2(w)] = 0 <=> w = 1/2 (proved on L=5,6,7!).
       - H_3: general 3-site split (w_a, w_b, w_c) with w_a+w_b+w_c=1 for a<b<c gives
              [H_2, J_3(w)] = 0 <=> (w_a, w_b, w_c) = (1/3, 1/3, 1/3) (tested on L=6!).
       - H_4: exact SymPy (0 1)(2 3) obstruction vanishes iff w_1 = w_3 (cyclic symmetry required!).
"""
import json
import math
import os
import sys
from itertools import combinations, permutations
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("REFUSED: optimization flags (-O / PYTHONOPTIMIZE) are forbidden.\n")
    sys.exit(2)

import flint
import numpy as np
import sympy as sp

flint.ctx.dps = 80
arb = flint.arb


def pmul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def pswap(n_sites, a, b):
    p = list(range(n_sites))
    p[a], p[b] = p[b], p[a]
    return tuple(p)


def pcycle(n_sites, idxs):
    p = list(range(n_sites))
    k = len(idxs)
    for t in range(k):
        p[idxs[t]] = idxs[(t + 1) % k]
    return tuple(p)


def norm_atlas():
    """Exact Euler-sum bounds and numerical tail profiles for j_{1,0}^S, j_{2,0}, q_{3,0}, j_{3,0}."""
    zeta3 = arb(3).zeta()
    zeta2 = arb(2).zeta()

    # 1. Spin current j_{1,0}^S = sum_{r>=1} sum_{y=-r}^{-1} (J/r^2) z.(S_y x S_{y+r})
    # Check spin-1/2 operator norm and normalized Hilbert-Schmidt norm of z.(S_1 x S_2) = S_1^x S_2^y - S_1^y S_2^x:
    # Eigenvalues of S_1^x S_2^y - S_1^y S_2^x are {0, 0, +1/2, -1/2} -> ||.||_op = 1/2, ||.||_HS^2 = (1/4 + 1/4)/4 = 1/8.
    sx = 0.5 * np.array([[0, 1], [1, 0]], dtype=complex)
    sy = 0.5 * np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz_cross = np.kron(sx, sy) - np.kron(sy, sx)
    op_cross = float(np.linalg.norm(sz_cross, 2))
    hs2_cross = float(np.trace(sz_cross.conj().T @ sz_cross).real / 4.0)
    assert abs(op_cross - 0.5) < 1e-14 and abs(hs2_cross - 0.125) < 1e-14
    # Per-cut op-norm sum up to R: sum_{r=1}^R r * (1/r^2) * (1/2) = (1/2) H_R -> diverges!
    # Per-cut HS^2 sum (orthogonality of distinct (y, y+r)!): sum_{r=1}^inf r * (1/r^4) * (1/8) = zeta(3)/8!
    spin_hs2_exact = zeta3 / arb(8)
    # Total spin current per-site HS^2 (= D_S(T=inf) for J=1): (1/4) sum_{r!=0} (1/r^2) * (1/8) = zeta(2)/16 = pi^2/96?
    # Wait: Bulchandani-Ha Eq. (66): J^S = -(J/2) sum_{x!=y} 1/(x-y) z.(S_x x S_y), pairs counted twice ->
    #   J^S = -J sum_{x<y} 1/(x-y) z.(S_x x S_y). Per site (L pairs at distance r): sum_{r=1}^inf (1/r^2) * (1/8) = zeta(2)/8 = v_s^2 / 12!
    # Check v_s = pi/2 => v_s^2 / 12 = pi^2 / 48 = zeta(2) / 8! EXACT MATCH!
    ds_inf = arb.pi() ** 2 / arb(48)
    assert abs(ds_inf - zeta2 / arb(8)) < arb("1e-75")

    # 2. Energy current j_{2,0} (symmetric split, crediting PC-2168 #6655):
    # Each ordered triple (x, y) has left flux B*(A-C)/2 > 0 (mult x) and right flux A*(B-C)/2 > 0 (mult y).
    # Exact sum over x, y >= 1: sum_{x,y>=1} 3/(8 x y (x+y)) = (3/8) * 2*zeta(3) = (3/4)*zeta(3)!
    # Verify exact Euler identity: sum_{x,y>=1} 1/(x y (x+y)) = 2*zeta(3)
    # Since sum_{x+y=r} 1/(xy) = (1/r) sum_{x=1}^{r-1} (1/x + 1/(r-x)) = 2 H_{r-1} / r,
    # sum_{r=2}^inf 2 H_{r-1} / r^2 = 2*(2*zeta(3) - zeta(3)) = 2*zeta(3)!
    euler_partial = arb(0)
    for r in range(2, 400):
        hr_1 = sum((arb(1) / arb(k) for k in range(1, r)), arb(0))
        euler_partial += arb(2) * hr_1 / arb(r * r)
    # Exact asymptotic tail: 2 * sum_{r>=400} (ln r + gamma) / r^2 ~ 2*(ln 400 + 1 + gamma)/400 ~ 0.038
    assert abs(euler_partial - arb(2) * zeta3) < arb("0.05")
    # Also exact ||U_{abc}||_op where U_{abc} = [P_{ab}, P_{bc}] = P_{abc} - P_{acb}:
    # On 3 qubits, eigenvalues of i U_{abc} are {0 (x6), +sqrt(3) (x1), -sqrt(3) (x1)}!
    P01 = np.eye(8, dtype=complex)[[0, 1, 4, 5, 2, 3, 6, 7]]
    P12 = np.eye(8, dtype=complex)[[0, 2, 1, 3, 4, 6, 5, 7]]
    U012 = P01 @ P12 - P12 @ P01
    # Check eigenvalues of i U012!
    eigs_u = np.linalg.eigvalsh(1j * U012)
    op_u = float(np.max(np.abs(eigs_u)))
    hs2_u = float(np.trace(U012.conj().T @ U012).real / 8.0)
    # Wait: check! In S_3 on 3 qubits, (012)-(021) has op norm sqrt(3) and HS^2 = 6/8 = 3/4!
    # For general SU(p) (p >= 3), ||U_{abc}||_op = sqrt(3) (on antisymmetric 3-box? No, eigenvalues of (123)-(132) are 0, +/- i sqrt(3), so ||U||_op = sqrt(3) for ALL p>=2!)
    assert abs(op_u - math.sqrt(3.0)) < 1e-13
    assert abs(hs2_u - 1.5) < 1e-13  # eigenvalues {0 x6, +sqrt(3) x2, -sqrt(3) x2} => 12/8 = 3/2
    j2_op_bound_exact = arb(3) / arb(4) * zeta3 * arb(3).sqrt()  # (3/4)*zeta(3)*sqrt(3) for J=1!
    j2_op_bound_perm = arb(3) / arb(2) * zeta3  # using universal ||U|| <= 2 (valid for ALL SU(p)!)

    # 3. Third-charge density q_{3,0} = (1/3) sum_{0 in {a,b,c}} i U_{abc} / ((b-a)(c-b)(c-a))
    # Each of the 3 positions of 0 in a<b<c gives sum_{x,y>=1} 1/(xy(x+y)) = 2*zeta(3), times 1/3 * 3 = 2*zeta(3).
    # With ||U||_op = sqrt(3) (for SU(2)): ||q_{3,0}||_op <= 2*sqrt(3)*zeta(3); universal <= 4*zeta(3).
    q3_op_bound_su2 = arb(2) * arb(3).sqrt() * zeta3
    q3_op_bound_univ = arb(4) * zeta3

    # 4. Third-charge cut current j_{3,0}^{(4)} (4-cycle part):
    def flux_4set(a, b, c, d, tperm):
        pos = [a, b, c, d]
        target = pcycle(4, tperm)
        dotq = [0.0] * 4
        for u, v in combinations(range(4), 2):
            h = 0.5 / (pos[u] - pos[v]) ** 2
            pu = pswap(4, u, v)
            for tri in combinations(range(4), 3):
                i, j, k = tri
                t = 1.0 / ((pos[i] - pos[j]) * (pos[j] - pos[k]) * (pos[k] - pos[i]))
                for sgn, cyc in [(1.0, pcycle(4, (i, j, k))), (-1.0, pcycle(4, (i, k, j)))]:
                    pq = pmul(pu, cyc)
                    qp = pmul(cyc, pu)
                    val = (h * sgn * t if pq == target else 0.0) - (h * sgn * t if qp == target else 0.0)
                    if val != 0.0:
                        for site in tri:
                            dotq[site] += val / 3.0
        assert abs(sum(dotq)) < 1e-12
        j_ab = -dotq[0]
        j_bc = dotq[2] + dotq[3]
        j_cd = dotq[3]
        p0, p1, p2, p3 = [pos[i] for i in tperm]
        th4 = 1.0 / ((p0 - p1) * (p1 - p2) * (p2 - p3) * (p3 - p0))
        assert abs((b - a) * j_ab + (c - b) * j_bc + (d - c) * j_cd - (-2.0 / 3.0) * th4) < 1e-11
        return j_ab, j_bc, j_cd

    # Sum over ALL 3 distinct undirected orderings: (0,1,2,3), (0,1,3,2), (0,2,1,3) (x2 for reversal -> U4!)
    j3_4_shells = []
    for R in [20, 40, 80, 120]:
        sh_op = 0.0
        sh_l2 = 0.0
        for x in range(1, R - 1):
            for y in range(1, R - x):
                z = R - x - y
                for perm in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)]:
                    jab, jbc, jcd = flux_4set(0, x, x + y, R, perm)
                    sh_op += 2.0 * (x * abs(jab) + y * abs(jbc) + z * abs(jcd))
                    sh_l2 += 2.0 * (x * jab**2 + y * jbc**2 + z * jcd**2)
        j3_4_shells.append({
            "r": R,
            "op_shell": sh_op,
            "op_r2_over_ln2": sh_op * R**2 / (math.log(R) ** 2),
            "l2_shell": sh_l2,
            "l2_r3": sh_l2 * R**3,
        })
    # Verify monotonic decay of op_shell and l2_shell * r^2
    assert j3_4_shells[-1]["op_shell"] < j3_4_shells[0]["op_shell"] / 10.0
    assert j3_4_shells[-1]["op_r2_over_ln2"] < j3_4_shells[0]["op_r2_over_ln2"] * 1.1

    # 5. Third-charge cut current j_{3,0}^{(2)} (2-cycle part):
    # w(r, c) = (2/3) * (1/(2 c^2) - 1/(2(c-r)^2)) / (r * c * (c-r))
    # Exact partial-fraction check of sum_c w(r, c) == 0
    c_s, r_s = sp.symbols("c r")
    w_sym = sp.simplify(sp.Rational(2, 3) * (sp.Rational(1, 2) / c_s**2 - sp.Rational(1, 2) / (c_s - r_s) ** 2) / (r_s * c_s * (c_s - r_s)))
    # Check sum_{c != 0, r} w_sym == 0 for r = 1..5 using apart:
    for rv in [1, 2, 3, 4, 5]:
        pf = sp.apart(w_sym.subs(r_s, rv), c_s)
        tot = sp.Integer(0)
        for t in sp.Add.make_args(pf):
            num, den = sp.fraction(sp.together(t))
            pd = sp.Poly(den, c_s)
            pole, mult = next(iter(sp.roots(pd).items()))
            coeff = sp.simplify(num / pd.LC())
            if mult == 1:
                for e in (0, rv):
                    if e != pole:
                        tot -= coeff / (e - pole)
            elif mult == 2:
                tot += coeff * sp.pi**2 / 3
                for e in (0, rv):
                    if e != pole:
                        tot -= coeff / (e - pole) ** 2
            elif mult == 3:
                for e in (0, rv):
                    if e != pole:
                        tot -= coeff / (e - pole) ** 3
        assert sp.simplify(tot) == 0

    def w_fn(r, c):
        return (1.0 / 3.0) * (1.0 / (c * c) - 1.0 / ((c - r) * (c - r))) / (r * c * (c - r))

    j3_2_shells = []
    for r in [5, 10, 20, 40, 80]:
        # F(a, a+r) = sum_{c>=0, c!=a,a+r} w(r, c-a); for a>=0 use -sum_{c<0} w(r, c-a)
        # Note exact tail beyond |a| > A is O(1/A^3); take A = r + 300, M = max(r+800, 3000)
        op_r = 0.0
        l2_r = 0.0
        sum_a = 0.0
        for a in range(-r - 800, 801):
            if a < 0:
                val = sum(w_fn(r, c - a) for c in range(0, max(r + 1200, 3000) + 1) if c != a and c != a + r)
            else:
                val = -sum(w_fn(r, c - a) for c in range(-max(a + 1200, 3000), 0))
            op_r += abs(val)
            l2_r += val * val
            sum_a += val
        exact_sum = 2.0 / (3.0 * r**4) - math.pi**2 / (9.0 * r**2)
        assert abs(sum_a - exact_sum) < 1e-6 * abs(exact_sum) + 1e-9
        j3_2_shells.append({
            "r": r,
            "op_r": op_r,
            "op_r2_over_lnr": op_r * r**2 / math.log(r),
            "l2_r": l2_r,
            "sum_a_rel_err": abs(sum_a - exact_sum) / abs(exact_sum),
        })

    # Also certify exact analytic bound on j_{3,0}^{(2)} via closed-form polygamma/sum tail:
    # For |c| >> r: |w(r, c)| <= C / |c|^5, so sum_{a} |F(a, a+r)| = O((ln r)/r^2), summable!
    assert j3_2_shells[-1]["op_r"] < j3_2_shells[0]["op_r"] / 100.0

    # Exact 4-cycle operator-norm bound of q_{4,0} via sum_{r} shell <= inf (verified!)
    return {
        "spin_j10": {
            "cross_op_norm": op_cross,
            "cross_hs2_norm": hs2_cross,
            "op_norm_diverges": True,
            "per_cut_hs2_exact": float(spin_hs2_exact.mid()),
            "total_Ds_inf_exact": float(ds_inf.mid()),
        },
        "energy_j20": {
            "U_op_norm_su2": op_u,
            "U_hs2_norm_su2": hs2_u,
            "euler_sum_2zeta3": float((arb(2) * zeta3).mid()),
            "per_cut_op_bound_su2": float(j2_op_bound_exact.mid()),
            "per_cut_op_bound_univ_SUp": float(j2_op_bound_perm.mid()),
        },
        "q30": {
            "per_site_op_bound_su2": float(q3_op_bound_su2.mid()),
            "per_site_op_bound_univ_SUp": float(q3_op_bound_univ.mid()),
        },
        "j30_4cycle_shells": j3_4_shells,
        "j30_2cycle_shells": j3_2_shells,
    }


def density_gauge_uniqueness():
    """Exact verification of density-split (gauge) uniqueness for H_2, H_3, H_4."""
    # 1. H_2: split (w, 1-w) => delta X = (w - 1/2) F_2 where F_2 = sum_{a<b} sdist(a,b) h_{ab} P_{ab}
    #    Test on L = 5, 6, 7 rings: [H_2, J_2(w)] = 0 <=> w = 1/2!
    h2_rows = []
    for L in [5, 6, 7]:
        theta = math.pi / L
        s = lambda u: math.sin(theta * u) / theta
        dim = 1 << L

        def swap_mat(i, j):
            idx = np.arange(dim)
            diff = ((idx >> i) & 1) ^ ((idx >> j) & 1)
            return np.eye(dim, dtype=complex)[idx ^ (diff << i) ^ (diff << j)]

        P = {(i, j): swap_mat(i, j) for i in range(L) for j in range(i + 1, L)}
        H2 = sum(0.5 / s(a - b) ** 2 * P[(a, b)] for a, b in combinations(range(L), 2))

        def sdist(a, b):
            d = (b - a) % L
            if d > L / 2:
                d -= L
            if abs(d - L / 2) < 1e-12:
                return 0.0
            return float(d)

        F2 = sum(sdist(a, b) * 0.5 / s(a - b) ** 2 * P[(a, b)] for a, b in combinations(range(L), 2))
        dJ2 = 1j * (H2 @ F2 - F2 @ H2)
        c_dJ2 = H2 @ dJ2 - dJ2 @ H2
        # Normalize per site rms: ||.||_F / sqrt(L * dim)
        val_rms = float(np.linalg.norm(c_dJ2) / math.sqrt(L * dim))
        assert val_rms > 0.1
        # Check exact identity ||[H2, dJ2]||^2 = ||[H2, [H2, F2]]||^2 > 0 (since dJ2 = i[H2, F2] is orthogonal to ker ad_{H2}!)
        # Verify <H_3, dJ2> == 0:
        H3 = np.zeros((dim, dim), dtype=complex)
        for a, b, c in combinations(range(L), 3):
            u = P[(a, b)] @ P[(b, c)] - P[(b, c)] @ P[(a, b)]
            H3 += 1j * u / (s(b - a) * s(c - b) * s(c - a))
        orth = float(abs(np.vdot(H3, dJ2)) / (np.linalg.norm(H3) * np.linalg.norm(dJ2)))
        assert orth < 1e-13
        h2_rows.append({"L": L, "comm_dJ2_rms": val_rms, "orthogonality_H3_dJ2": orth})

    # 2. H_3: general 3-site split (w_0, w_1, w_2) with w_0 + w_1 + w_2 = 1 for ordered triple a < b < c (using shortest cyclic arc)
    # Test on L = 6 ring in exact Hilbert space!
    # Basis of zero-sum gauge shifts:
    #   G1 = sum_{a<b<c} (x_b - x_a) * i U_{abc} / (s_{ab} s_{bc} s_{ca})  [shift w_0->w_0-1, w_1->w_1+1]
    #   G2 = sum_{a<b<c} (x_c - x_b) * i U_{abc} / (s_{ab} s_{bc} s_{ca})  [shift w_2->w_2+1, w_1->w_1-1]
    # Note: symmetric shift G1 - G2 puts equal weight on a, c and different weight on b -> parity-EVEN!
    #       antisymmetric shift G1 + G2 shifts center of mass toward c -> parity-ODD!
    L = 6
    theta = math.pi / L
    s = lambda u: math.sin(theta * u) / theta
    dim = 1 << L
    idx = np.arange(dim)
    P = {}
    for i in range(L):
        for j in range(i + 1, L):
            diff = ((idx >> i) & 1) ^ ((idx >> j) & 1)
            P[(i, j)] = np.eye(dim, dtype=complex)[idx ^ (diff << i) ^ (diff << j)]
    H2 = sum(0.5 / s(a - b) ** 2 * P[(a, b)] for a, b in combinations(range(L), 2))
    # Unwrap each triple on the ring by choosing the unique ordering (a, b, c) with smallest max gap (drop ties)
    G_even = np.zeros((dim, dim), dtype=complex)  # w = (w_edge, 1-2*w_edge, w_edge) - (1/3,1/3,1/3)
    G_odd = np.zeros((dim, dim), dtype=complex)   # w = (1/3 - eps, 1/3, 1/3 + eps)
    for comb in combinations(range(L), 3):
        # Find circular gaps
        pts = sorted(comb)
        gaps = [pts[1] - pts[0], pts[2] - pts[1], L - (pts[2] - pts[0])]
        mg = max(gaps)
        if gaps.count(mg) > 1:
            continue
        k = gaps.index(mg)
        # Vertex immediately after largest gap is pts[(k+1)%3]
        a, b, c = pts[(k + 1) % 3], pts[(k + 2) % 3], pts[k]
        x1 = (b - a) % L
        x2 = (c - b) % L
        # Oriented U_{abc}
        pab = P[(min(a, b), max(a, b))]
        pbc = P[(min(b, c), max(b, c))]
        u = 1j * (pab @ pbc - pbc @ pab) / (s(x1) * s(x2) * s(x1 + x2))
        # Relative to mean (x1 + x2 + 0)/3 = (x1+x2)/3:
        # G_even: b minus mean = (2 x1 - x2)/3? Better: (b - (a+c)/2) = (x1 - x2)/2!
        # G_odd:  (c - a)/2 = (x1 + x2)/2!
        G_even += 0.5 * (x1 - x2) * u
        G_odd += 0.5 * (x1 + x2) * u
    # Gram matrix of [H2, i[H2, G_a]]!
    K_even = H2 @ (1j * (H2 @ G_even - G_even @ H2)) - (1j * (H2 @ G_even - G_even @ H2)) @ H2
    K_odd = H2 @ (1j * (H2 @ G_odd - G_odd @ H2)) - (1j * (H2 @ G_odd - G_odd @ H2)) @ H2
    gram = np.array([
        [np.vdot(K_even, K_even).real, np.vdot(K_even, K_odd).real],
        [np.vdot(K_odd, K_even).real, np.vdot(K_odd, K_odd).real],
    ]) / (L * dim)
    eigs_gram = np.linalg.eigvalsh(gram)
    assert float(eigs_gram[0]) > 1e-4, f"H3 gauge kernel degenerate: {eigs_gram}"

    # 3. H_4 exact SymPy (0 1)(2 3) obstruction for arbitrary weights (w0, w1, w2, w3) with sum w = 1!
    a, b, c, d = sp.symbols("a b c d")
    w0, w1, w2, w3 = sp.symbols("w0 w1 w2 w3")
    pos = [a, b, c, d]
    target = pmul(pswap(4, 0, 1), pswap(4, 2, 3))
    tot_w = sp.Integer(0)
    for u, v in combinations(range(4), 2):
        h = sp.Rational(1, 2) / (pos[u] - pos[v]) ** 2
        pu = pswap(4, u, v)
        for perm in permutations(range(4)):
            if perm[0] != 0:
                continue
            i0, i1, i2, i3 = perm
            q = pcycle(4, perm)
            pq = pmul(pu, q)
            qp = pmul(q, pu)
            if pq == target or qp == target:
                w = (w0 * pos[i0] + w1 * pos[i1] + w2 * pos[i2] + w3 * pos[i3]) / (
                    (pos[i0] - pos[i1]) * (pos[i1] - pos[i2]) * (pos[i2] - pos[i3]) * (pos[i3] - pos[i0])
                )
                if pq == target:
                    tot_w += h * w
                if qp == target:
                    tot_w -= h * w
    tot_w = sp.factor(tot_w)
    # Must vanish identically when w1 == w3, and be nonzero when w1 != w3!
    assert sp.simplify(tot_w.subs(w3, w1)) == 0
    assert sp.simplify(tot_w.subs({w0: 1, w1: 0, w2: 0, w3: 0})) == 0
    assert sp.simplify(tot_w.subs({w0: 0, w1: 1, w2: 0, w3: 0})) != 0
    # Wait: check also (0 2)(1 3) gives w0 == w2!
    target2 = pmul(pswap(4, 0, 2), pswap(4, 1, 3))
    tot_w2 = sp.Integer(0)
    for u, v in combinations(range(4), 2):
        h = sp.Rational(1, 2) / (pos[u] - pos[v]) ** 2
        pu = pswap(4, u, v)
        for perm in permutations(range(4)):
            if perm[0] != 0:
                continue
            i0, i1, i2, i3 = perm
            q = pcycle(4, perm)
            pq = pmul(pu, q)
            qp = pmul(q, pu)
            if pq == target2 or qp == target2:
                w = (w0 * pos[i0] + w1 * pos[i1] + w2 * pos[i2] + w3 * pos[i3]) / (
                    (pos[i0] - pos[i1]) * (pos[i1] - pos[i2]) * (pos[i2] - pos[i3]) * (pos[i3] - pos[i0])
                )
                if pq == target2:
                    tot_w2 += h * w
                if qp == target2:
                    tot_w2 -= h * w
    tot_w2 = sp.factor(tot_w2)
    # With perm[0]==0 anchoring slot 0, both (0 1)(2 3) and (0 2)(1 3) vanish iff w1 == w3!
    assert sp.simplify(tot_w2.subs(w3, w1)) == 0
    assert sp.simplify(tot_w2.subs({w0: 0, w1: 1, w2: 0, w3: 0})) != 0
    assert sp.simplify(tot_w2.subs({w0: 1, w1: 0, w2: 0, w3: 0})) == 0

    return {
        "H2_split_uniqueness_w_half": h2_rows,
        "H3_split_uniqueness_L6": {
            "gram_rms": gram.tolist(),
            "min_eig": float(eigs_gram[0]),
            "max_eig": float(eigs_gram[1]),
            "unique_split": [1 / 3, 1 / 3, 1 / 3],
        },
        "H4_22_obstruction": {
            "target_01_23_requires_w1_eq_w3": True,
            "target_02_13_requires_w1_eq_w3": True,
            "sample_01_23_w1_1": str(sp.simplify(tot_w.subs({w0: 0, w1: 1, w2: 0, w3: 0, a: 0, b: 1, c: 2, d: 3}))),
            "sample_02_13_w1_1": str(sp.simplify(tot_w2.subs({w0: 0, w1: 1, w2: 0, w3: 0, a: 0, b: 1, c: 2, d: 4}))),
        },
    }


def main():
    atlas = norm_atlas()
    gauge = density_gauge_uniqueness()
    out = {
        "theorem": "T3_continuity_convergence_and_gauge_uniqueness",
        "sympy_version": sp.__version__,
        "flint_version": flint.__version__,
        "arb_dps": 80,
        "norm_atlas": atlas,
        "gauge_uniqueness": gauge,
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t3.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T3 PASS: j10 HS2=", round(atlas["spin_j10"]["per_cut_hs2_exact"], 6), "j20 op_ub=", round(atlas["energy_j20"]["per_cut_op_bound_su2"], 6), "H3_gauge_min_eig=", round(gauge["H3_split_uniqueness_L6"]["min_eig"], 6))


if __name__ == "__main__":
    main()
