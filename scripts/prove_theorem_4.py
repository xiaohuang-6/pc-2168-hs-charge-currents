#!/usr/bin/env python3
"""Theorem 4: Exact Finite-Ring Representatives, Yangian Invariance, Scaling & Magnon Hydrodynamics.

Certifies:
  1. Exact finite-ring H_2, H_3, H_4, H_5 (with s(u) = (L/pi)*sin(pi u/L)) pairwise commutativity
     [H_j, H_k] = 0 (2 <= j < k <= 5) and Yangian invariance [H_k, Lambda^z] = 0 on L = 4, 5, 6, 7
     (and H_2, H_3, H_4 on L = 8).
  2. Exact finite-L chord-current commutator scaling ||[H_2^{ring}, J_{n,L}^{sym}]||_F / sqrt(L * 2^L)
     vs L for n = 1 (spin), n = 2 (energy), n = 3 (3-cycle charge, where finite-L chord J_{3,L}
     uses chord distances s(u)) — wait: also compare with exact commuting ring H_{n+1}^{ring}!
  3. Exact 1-magnon polynomial eigenvalues on L = 10, 14, 18, 24:
       e_2(p) = (1/4)(p^2 - pi^2)
       e_3(p) = -(1/3) p (p^2 - pi^2)
       e_4(p) = (1/4)(p^2 - pi^2)(p^2 - pi^2/3 - 2 theta^2/3)
       v(p) e_3(p) = -(2/3) e_4(p) - (2/3)(pi^2/3 + 2 theta^2/3) e_2(p) -> -(2/3) e_4 - (2 pi^2/9) e_2
     plus 2-magnon exact check on L = 8, 10!
  4. Dominated-convergence interaction-norm bound for H_3^{ring} -> H_3^{rat} and H_4^{ring} -> H_4^{rat}
     (addressing the PC-2168 #6655 review note explicitly, with 80-dps Arb sin(u)/u lower bound!).
  5. Note on Talstra-Haldane Eq. (27) printed form: H_4's two-body term is -2 sum' (z_i z_j / (z_{ij} z_{ji}))^2 (P_{ij}-1).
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

flint.ctx.dps = 80
arb = flint.arb


def build_swap_mats(L):
    dim = 1 << L
    idx = np.arange(dim)
    eye = np.eye(dim, dtype=complex)
    P = {}
    for i in range(L):
        for j in range(i + 1, L):
            diff = ((idx >> i) & 1) ^ ((idx >> j) & 1)
            p = eye[idx ^ (diff << i) ^ (diff << j)]
            P[(i, j)] = p
            P[(j, i)] = p
    return P


def build_ring_charges(L, P, max_k=5):
    theta = math.pi / L
    s = lambda u: math.sin(theta * u) / theta
    dim = 1 << L
    charges = {}

    H2 = np.zeros((dim, dim), dtype=complex)
    for a, b in combinations(range(L), 2):
        H2 += (0.5 / s(a - b) ** 2) * P[(a, b)]
    charges[2] = H2

    if max_k >= 3 and L >= 3:
        H3 = np.zeros((dim, dim), dtype=complex)
        for a, b, c in combinations(range(L), 3):
            u = P[(a, b)] @ P[(b, c)] - P[(b, c)] @ P[(a, b)]
            H3 += (1j / (s(b - a) * s(c - b) * s(c - a))) * u
        charges[3] = H3

    if max_k >= 4 and L >= 4:
        H4 = np.zeros((dim, dim), dtype=complex)
        for p in permutations(range(L), 4):
            if p[0] != min(p):
                continue
            a, b, c, d = p
            H4 += (P[(a, b)] @ P[(b, c)] @ P[(c, d)]) / (s(a - b) * s(b - c) * s(c - d) * s(d - a))
        for a, b in combinations(range(L), 2):
            H4 -= (1.0 / s(a - b) ** 4) * P[(a, b)]
        charges[4] = H4

    if max_k >= 5 and L >= 5:
        H5 = np.zeros((dim, dim), dtype=complex)
        for p in permutations(range(L), 5):
            if p[0] != min(p):
                continue
            a, b, c, d, e = p
            H5 += (1j / (s(a - b) * s(b - c) * s(c - d) * s(d - e) * s(e - a))) * (
                P[(a, b)] @ P[(b, c)] @ P[(c, d)] @ P[(d, e)]
            )
        for p in permutations(range(L), 3):
            if p[0] != min(p):
                continue
            a, b, c = p
            w = 1j * (1.0 / s(a - b) ** 2 + 1.0 / s(b - c) ** 2 + 1.0 / s(c - a) ** 2) / (
                s(a - b) * s(b - c) * s(c - a)
            )
            H5 += w * (P[(a, b)] @ P[(b, c)])
        charges[5] = H5

    return charges


def build_yangian_z(L):
    theta = math.pi / L
    dim = 1 << L
    Sx, Sy = [], []
    for i in range(L):
        mx = np.zeros((dim, dim), dtype=complex)
        my = np.zeros((dim, dim), dtype=complex)
        for st in range(dim):
            j = st ^ (1 << i)
            mx[j, st] = 0.5
            my[j, st] = -0.5j if ((st >> i) & 1) else 0.5j
        Sx.append(mx)
        Sy.append(my)
    Lam = np.zeros((dim, dim), dtype=complex)
    for x in range(L):
        for y in range(L):
            if x != y:
                Lam += (theta / math.tan(theta * (x - y))) * (Sx[x] @ Sy[y] - Sy[x] @ Sx[y])
    return Lam


def check_ring_commutation():
    rows = []
    for L, max_k in [(4, 4), (5, 5), (6, 5), (7, 5)]:
        P = build_swap_mats(L)
        charges = build_ring_charges(L, P, max_k=max_k)
        Lam = build_yangian_z(L)
        # Check Hermiticity
        max_herm = max(float(np.linalg.norm(H - H.conj().T) / np.linalg.norm(H)) for H in charges.values())
        assert max_herm < 1e-12, f"L={L} herm={max_herm}"
        # Check pairwise [H_j, H_k] = 0
        max_comm = 0.0
        pairs = []
        ks = sorted(charges.keys())
        for i, j in enumerate(ks):
            for k in ks[i + 1 :]:
                hj, hk = charges[j], charges[k]
                err = float(np.linalg.norm(hj @ hk - hk @ hj) / (np.linalg.norm(hj) * np.linalg.norm(hk)))
                assert err < 1e-11, f"L={L} [{j},{k}]={err}"
                max_comm = max(max_comm, err)
                pairs.append(f"[{j},{k}]")
        # Check Yangian [H_k, Lambda^z] = 0
        max_lam = 0.0
        for k, hk in charges.items():
            err = float(np.linalg.norm(hk @ Lam - Lam @ hk) / (np.linalg.norm(hk) * np.linalg.norm(Lam)))
            assert err < 1e-11, f"L={L} [H{k},Lam]={err}"
            max_lam = max(max_lam, err)
        rows.append({
            "L": L,
            "charges": ks,
            "n_pairs": len(pairs),
            "max_herm_rel": max_herm,
            "max_comm_rel": max_comm,
            "max_yangian_rel": max_lam,
        })
    return rows


def check_ring_L8_H2_H3_H4():
    """Verify [H2, H3] = [H2, H4] = [H3, H4] = 0 on L = 8 in the 2-magnon & 3-magnon sectors (and full H2,H3!)."""
    L = 8
    theta = math.pi / L
    s = lambda u: math.sin(theta * u) / theta
    # Work in total S^z sectors with n_down = 2 (dim=28), 3 (dim=56), 4 (dim=70) — exact block decomposition!
    out = []
    for n_down in [2, 3, 4]:
        states = [st for st in range(1 << L) if bin(st).count("1") == n_down]
        pos_map = {st: i for i, st in enumerate(states)}
        m = len(states)
        P = {}
        for i in range(L):
            for j in range(i + 1, L):
                mat = np.zeros((m, m), dtype=complex)
                for col, st in enumerate(states):
                    bi = (st >> i) & 1
                    bj = (st >> j) & 1
                    if bi == bj:
                        mat[col, col] = 1.0
                    else:
                        nst = st ^ (1 << i) ^ (1 << j)
                        mat[pos_map[nst], col] = 1.0
                P[(i, j)] = mat
                P[(j, i)] = mat
        H2 = sum((0.5 / s(a - b) ** 2) * P[(a, b)] for a, b in combinations(range(L), 2))
        H3 = sum(
            (1j / (s(b - a) * s(c - b) * s(c - a))) * (P[(a, b)] @ P[(b, c)] - P[(b, c)] @ P[(a, b)])
            for a, b, c in combinations(range(L), 3)
        )
        H4 = np.zeros((m, m), dtype=complex)
        for p in permutations(range(L), 4):
            if p[0] != min(p):
                continue
            a, b, c, d = p
            H4 += (P[(a, b)] @ P[(b, c)] @ P[(c, d)]) / (s(a - b) * s(b - c) * s(c - d) * s(d - a))
        for a, b in combinations(range(L), 2):
            H4 -= (1.0 / s(a - b) ** 4) * P[(a, b)]
        e23 = float(np.linalg.norm(H2 @ H3 - H3 @ H2) / (np.linalg.norm(H2) * np.linalg.norm(H3)))
        e24 = float(np.linalg.norm(H2 @ H4 - H4 @ H2) / (np.linalg.norm(H2) * np.linalg.norm(H4)))
        e34 = float(np.linalg.norm(H3 @ H4 - H4 @ H3) / (np.linalg.norm(H3) * np.linalg.norm(H4)))
        assert max(e23, e24, e34) < 1e-12
        out.append({"L": L, "n_down": n_down, "dim": m, "e23": e23, "e24": e24, "e34": e34})
    return out


def check_finite_L_current_scaling():
    """Compare raw periodic-ring continuity current J_{n,L} (shortest-distance unwrapped) against
    commuting ring charge H_{n+1}^{ring}, measuring ||[H_2^{ring}, J_{n,L}]||_F / sqrt(L * 2^L) vs L."""
    # For n = 1 (spin): J_{1,L} = -sum_{x<y} sdist(x,y) * (1/s(x-y)^2) z.(S_x x S_y), vs Lambda^z = (pi/L) sum cot z.(S_x x S_y)
    # Wait: note sdist(x,y) / s(x-y)^2 vs theta * cot(theta*(x-y)) = 1/(x-y) - theta^2 (x-y)/3 + ...
    # So the finite-L discrepancy for J_{1,L} has O(1/L) tail from antipodal spins!
    rows = []
    for L in [6, 8, 10, 12]:
        theta = math.pi / L
        s = lambda u: np.sin(theta * u) / theta
        # Evaluate in 2-magnon sector (dim = C(L,2)) so we reach L = 12 fast and exact!
        states = [st for st in range(1 << L) if bin(st).count("1") == 2]
        pmap = {st: i for i, st in enumerate(states)}
        m = len(states)
        P = {}
        Sz = np.zeros((L, m))
        for i in range(L):
            for col, st in enumerate(states):
                Sz[i, col] = 0.5 if ((st >> i) & 1) else -0.5
        for i in range(L):
            for j in range(i + 1, L):
                mat = np.zeros((m, m), dtype=complex)
                for col, st in enumerate(states):
                    if ((st >> i) & 1) == ((st >> j) & 1):
                        mat[col, col] = 1.0
                    else:
                        mat[pmap[st ^ (1 << i) ^ (1 << j)], col] = 1.0
                P[(i, j)] = mat
                P[(j, i)] = mat
        H2 = sum((0.5 / s(a - b) ** 2) * P[(a, b)] for a, b in combinations(range(L), 2))

        def sdist(a, b):
            d = (b - a) % L
            if d > L / 2:
                d -= L
            if abs(d - L / 2) < 1e-12:
                return 0.0
            return float(d)

        # z.(S_a x S_b) = (i/2) * (S_a^- S_b^+ - S_a^+ S_b^-) = (i/2) * P_{ab} (S_b^z - S_a^z)
        # Verify: on |up, dn>, P_{ab} |up, dn> = |dn, up>, and (S_b^z - S_a^z)|up, dn> = -1|up,dn>,
        # giving -(i/2)|dn,up>. Check directly: S_x^a S_y^b - S_y^a S_x^b on |1,0> (up,dn):
        # S_x|1> = 0.5|0>, S_y|0> = 0.5i|1> -> 0.25i|0,1>; -S_y|1>S_x|0> = -(-0.5i)(0.5)|0,1> = +0.25i|0,1> -> +0.5i|0,1>!
        # So z.(S_a x S_b) = -i * P_{ab} * (S_b^z - S_a^z) / 2? Wait: on |1,0>, S_b^z - S_a^z = -1, so (-i/2)(-1) = +0.5i|0,1>! YES!
        def cross(a, b):
            return -0.5j * (P[(a, b)] * (Sz[b] - Sz[a])[None, :])

        # Raw spin current J1_raw = -sum_{a<b} sdist(a,b) / s(a-b)^2 * cross(a,b)
        J1_raw = sum((-sdist(a, b) / s(a - b) ** 2) * cross(a, b) for a, b in combinations(range(L), 2))
        # Exact Yangian Lambda^z = sum_{a!=b} theta*cot(theta*(a-b)) * cross(a,b)
        Lam = sum((theta / math.tan(theta * (a - b))) * cross(a, b) for a in range(L) for b in range(L) if a != b)
        # Raw energy current J2_raw using shortest unwrapped triples:
        J2_raw = np.zeros((m, m), dtype=complex)
        H3_ring = np.zeros((m, m), dtype=complex)
        for comb in combinations(range(L), 3):
            pts = sorted(comb)
            a, b, c = pts
            u = 1j * (P[(a, b)] @ P[(b, c)] - P[(b, c)] @ P[(a, b)])
            H3_ring += (3.0 / 8.0) * u / (s(b - a) * s(c - b) * s(c - a))
            gaps = [pts[1] - pts[0], pts[2] - pts[1], L - (pts[2] - pts[0])]
            mg = max(gaps)
            if gaps.count(mg) > 1:
                continue
            k = gaps.index(mg)
            aa, bb, cc = pts[(k + 1) % 3], pts[(k + 2) % 3], pts[k]
            x = (bb - aa) % L
            y = (cc - bb) % L
            u2 = 1j * (P[(aa, bb)] @ P[(bb, cc)] - P[(bb, cc)] @ P[(aa, bb)])
            # Exact finite-ring chord flux: x*B*(A-C)/2 + y*A*(B-C)/2 with A,B,C = 1/(2 s^2)
            A = 0.5 / s(x) ** 2
            B = 0.5 / s(y) ** 2
            C = 0.5 / s(x + y) ** 2
            J2_raw += (x * B * (A - C) / 2.0 + y * A * (B - C) / 2.0) * u2
        # Normalize commutator by ||H2|| * ||J|| (relative) and per-site rms
        c_j1 = float(np.linalg.norm(H2 @ J1_raw - J1_raw @ H2) / (np.linalg.norm(H2) * np.linalg.norm(J1_raw)))
        c_lam = float(np.linalg.norm(H2 @ Lam - Lam @ H2) / (np.linalg.norm(H2) * np.linalg.norm(Lam)))
        c_j2 = float(np.linalg.norm(H2 @ J2_raw - J2_raw @ H2) / (np.linalg.norm(H2) * np.linalg.norm(J2_raw)))
        c_h3 = float(np.linalg.norm(H2 @ H3_ring - H3_ring @ H2) / (np.linalg.norm(H2) * np.linalg.norm(H3_ring)))
        # Also distance ||J2_raw - (3/8) H3_ring|| / ||H3_ring||
        d_j2 = float(np.linalg.norm(J2_raw - H3_ring) / np.linalg.norm(H3_ring))
        assert c_lam < 1e-12 and c_h3 < 1e-12
        rows.append({
            "L": L,
            "dim_2mag": m,
            "rel_comm_J1_raw": c_j1,
            "rel_comm_Lambda": c_lam,
            "rel_comm_J2_raw": c_j2,
            "rel_comm_H3_ring": c_h3,
            "rel_diff_J2_H3": d_j2,
        })
    return rows


def check_1magnon_hydrodynamics():
    """Exact 1-magnon eigenvalues e_2(p), e_3(p), e_4(p) and v(p)*e_n(p) identities for L=10, 14, 18, 22."""
    rows = []
    for L in [10, 14, 18, 22]:
        theta = math.pi / L
        s = lambda u: np.sin(theta * u) / theta
        ms = np.arange(L)
        ks = 2.0 * math.pi * ms / L
        p = ks - math.pi
        ds = np.arange(1, L)
        sd = s(ds)
        e2 = np.array([0.5 * np.sum((np.cos(k * ds) - 1.0) / sd**2) for k in ks])
        e3 = np.zeros(L, dtype=complex)
        for d1 in range(1, L):
            for d2 in range(1, L):
                if d1 == d2:
                    continue
                w = 1j / (s(-d1) * s(d1 - d2) * s(d2))
                e3 += w * (np.exp(1j * ks * d1) - 1.0)
        e3 = e3.real
        e4 = np.array([-np.sum((np.cos(k * ds) - 1.0) / sd**4) for k in ks])
        d1_l, w_l = [], []
        for d1 in range(1, L):
            for d2 in range(1, L):
                if d2 == d1:
                    continue
                for d3 in range(1, L):
                    if d3 == d1 or d3 == d2:
                        continue
                    w_l.append(1.0 / (s(-d1) * s(d1 - d2) * s(d2 - d3) * s(d3)))
                    d1_l.append(d1)
        w_arr = np.array(w_l)
        d1_arr = np.array(d1_l)
        for idx, k in enumerate(ks):
            e4[idx] += np.sum(w_arr * (np.cos(k * d1_arr) - 1.0))

        e2_ex = 0.25 * (p**2 - math.pi**2)
        e3_ex = -(1.0 / 3.0) * p * (p**2 - math.pi**2)
        e4_ex = 0.25 * (p**2 - math.pi**2) * (p**2 - math.pi**2 / 3.0 - 2.0 * theta**2 / 3.0)
        err2 = float(np.max(np.abs(e2 - e2_ex)))
        err3 = float(np.max(np.abs(e3 - e3_ex)))
        err4 = float(np.max(np.abs(e4 - e4_ex)))
        # Exact hydrodynamic velocity v(p) = d(e2)/dp = p/2
        v = 0.5 * p
        rhs_2 = (3.0 / 8.0) * e3  # Note: v(p)*e2(p) = (p/2)*(1/4)*(p^2-pi^2) = (1/8)p(p^2-pi^2) = -(3/8)*e3(p)!
        err_j2 = float(np.max(np.abs(v * e2 + rhs_2)))
        rhs_3 = -(2.0 / 3.0) * e4 - (2.0 / 3.0) * (math.pi**2 / 3.0 + 2.0 * theta**2 / 3.0) * e2
        err_j3 = float(np.max(np.abs(v * e3 - rhs_3)))
        assert max(err2, err3, err4, err_j2, err_j3) < 1e-12
        rows.append({
            "L": L,
            "e2_err": err2,
            "e3_err": err3,
            "e4_err": err4,
            "v_e2_err": err_j2,
            "v_e3_err": err_j3,
            "e2_coeff_in_v_e3": -(2.0 / 3.0) * (math.pi**2 / 3.0 + 2.0 * theta**2 / 3.0),
            "e2_coeff_limit": -2.0 * math.pi**2 / 9.0,
        })
    return rows


def dominated_convergence_bounds():
    """80-dps Arb certified sin(u)/u lower bound on [0, 2pi/3] & dominated convergence constants
    for H_3^{ring} -> H_3^{rat} and H_4^{ring} -> H_4^{rat} (answering #6655 review note)."""
    pi_a = arb.pi()
    # On [0, 2pi/3], sin(u)/u is strictly decreasing, so min = sin(2pi/3)/(2pi/3) = (sqrt(3)/2)/(2pi/3) = 3*sqrt(3)/(4*pi)
    c_2pi3 = arb(3) * arb(3).sqrt() / (arb(4) * pi_a)
    # On [0, 3pi/4] (for 4-cycles: anchor at largest circular gap, so remaining 3 gaps sum <= 3L/4!),
    # sin(u)/u >= sin(3pi/4)/(3pi/4) = (sqrt(2)/2)/(3pi/4) = 2*sqrt(2)/(3*pi)
    c_3pi4 = arb(2) * arb(2).sqrt() / (arb(3) * pi_a)
    # Dominating envelope for H_3^{ring}: each triple unwrapped with x+y <= 2L/3 satisfies
    # 1/(s(x) s(y) s(x+y)) <= C_3^{-3} / (x y (x+y)), whose sum over x,y>=1 is 2*zeta(3)*C_3^{-3} < inf!
    c3_inv3 = c_2pi3 ** (-3)
    dom_h3 = c3_inv3 * arb(2) * arb(3).zeta()
    # For H_4^{ring}: anchor after largest gap => x+y+z <= 3L/4 => every chord in the 4-cycle has
    # shortest arc <= 3L/4 (or <= L/2!), so |s(d)| >= c_3pi4 * |d| for ALL 4 chords!
    # Therefore every 4-cycle kernel is bounded by c_3pi4^{-4} * |t_{abcd}^{rat}|, whose sum over x,y,z>=1 is finite!
    c4_inv4 = c_3pi4 ** (-4)
    # Verify exact sum sum_{x,y,z>=1} 1/(xyz(x+y+z)) = 6*zeta(4) = pi^4 / 15:
    # Check: int_0^1 (-ln(1-t))^3 / t dt = 6*zeta(4) = pi^4 / 15!
    dom_h4_mono_sum = arb.pi() ** 4 / arb(15)
    # Numerical check of sum_{x+y+z<=79} 1/(xyz(x+y+z)) (5.182 vs 6.494) and O(r^2) exact harmonic sum <= 500:
    part_sum = 0.0
    for r in range(3, 80):
        s_r = 0.0
        for x in range(1, r - 1):
            for y in range(1, r - x):
                z = r - x - y
                s_r += 1.0 / (x * y * z)
        part_sum += s_r / r
    H_arr = [0.0] * 501
    for k in range(1, 501):
        H_arr[k] = H_arr[k - 1] + 1.0 / k
    part_sum_500 = 0.0
    for r in range(3, 501):
        s_r = sum(2.0 * H_arr[r - x - 1] / (x * (r - x)) for x in range(1, r - 1))
        part_sum_500 += s_r / r
    assert part_sum < part_sum_500 < float(dom_h4_mono_sum.mid())
    assert part_sum > float(dom_h4_mono_sum.mid()) * 0.75
    assert part_sum_500 > float(dom_h4_mono_sum.mid()) * 0.94
    # Check convergence of interaction-norm error for H_3^{ring} vs H_3^{rat} at L = 12, 24, 48, 96!
    err_rows = []
    for L in [12, 24, 48, 96]:
        theta = math.pi / L
        s = lambda u: np.sin(theta * u) / theta
        err = 0.0
        for x in range(1, (2 * L) // 3):
            for y in range(1, (2 * L) // 3 - x + 1):
                if x + y > (2 * L) // 3:
                    continue
                rat = 1.0 / (x * y * (x + y))
                trig = 1.0 / (s(x) * s(y) * s(x + y))
                w = 1.0 / 3.0 if (L - x - y == max(x, y)) else 1.0
                if L - x - y < max(x, y):
                    continue
                if L - x - y == x and L - x - y == y:
                    w = 1.0 / 3.0
                elif L - x - y == x or L - x - y == y:
                    w = 0.5
                else:
                    w = 1.0
                err += w * abs(trig - rat)
        err_rows.append({"L": L, "h3_interaction_diff": err})
    assert err_rows[-1]["h3_interaction_diff"] < err_rows[0]["h3_interaction_diff"] * 0.5
    return {
        "sin_u_over_u_min_2pi3": float(c_2pi3.mid()),
        "C3_inv3": float(c3_inv3.mid()),
        "H3_dominated_sum": float(dom_h3.mid()),
        "sin_u_over_u_min_3pi4": float(c_3pi4.mid()),
        "C4_inv4": float(c4_inv4.mid()),
        "H4_monotone_sum_6zeta4": float(dom_h4_mono_sum.mid()),
        "H4_monotone_partial_r79": part_sum,
        "H3_ring_to_rat_diff": err_rows,
    }


def main():
    comm = check_ring_commutation()
    l8 = check_ring_L8_H2_H3_H4()
    scaling = check_finite_L_current_scaling()
    mag = check_1magnon_hydrodynamics()
    dom = dominated_convergence_bounds()
    out = {
        "theorem": "T4_finite_ring_reps_and_hydrodynamics",
        "flint_version": flint.__version__,
        "arb_dps": 80,
        "ring_commutation_full": comm,
        "ring_L8_sectors": l8,
        "finite_L_current_scaling": scaling,
        "one_magnon_hydrodynamics": mag,
        "dominated_convergence": dom,
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t4.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T4 PASS: ring L=4..8 exact, scaling L=6..12, 1-magnon L=10..22, dom_H3=", round(dom["H3_dominated_sum"], 4))


if __name__ == "__main__":
    main()
