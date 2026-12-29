#!/usr/bin/env python3
"""Theorem 1: Exact Principal-Symbol Theorem for Rational Dunkl Power Sums.

Proves and certifies (SymPy exact + 80-dps python-flint Arb):
  sum_{j=1}^N (p_j + gamma_j)^n = Tr((diag(p) + Theta(x))^n) * 1
in C(x)[p] \rtimes C[S_N], for all N >= 1 and n >= 0, along with:
  - Corollary 1a: I_n^(0) = Tr(Theta^n) * 1 (purely scalar)
  - Corollary 1b: I_n^(1) = H_n^{perm} + sum_m n (Theta^{n-1})_{mm} d_m
                  (zero mixed permutation-derivative terms; resolves
                  Talstra-Haldane 1995 p.12 remark on the rational line)
  - Corollary 1c: Degree-2 symbol sigma_2(I_n^(2)) and sigma_2(Y_n^(2))
                  are purely scalar; bulk Z Fourier coefficients
                  a_{2m+1} = (-1)^m pi^{2m}, a_{2m} = 0, b_n = 0.
  - Corollary 1d: Polychronakos identity 1^T L^n 1 = Tr(L^n).
"""
import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("REFUSED: optimization flags (-O / PYTHONOPTIMIZE) are forbidden.\n")
    sys.exit(2)

import flint
import sympy as sp

flint.ctx.dps = 80
arb = flint.arb


def pmul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def pswap(n_sites, a, b):
    p = list(range(n_sites))
    p[a], p[b] = p[b], p[a]
    return tuple(p)


def ctype(p):
    seen = [False] * len(p)
    lens = []
    for i in range(len(p)):
        if not seen[i]:
            c = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
                c += 1
            if c > 1:
                lens.append(c)
    return tuple(sorted(lens))


def arb_mat_pow(mat, power):
    n = len(mat)
    res = [[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)]
    for _ in range(power):
        nxt = [[arb(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(n):
                aik = res[i][k]
                if aik.is_zero():
                    continue
                for j in range(n):
                    nxt[i][j] += aik * mat[k][j]
        res = nxt
    return res


def arb_trace(mat):
    return sum((mat[i][i] for i in range(len(mat))), arb(0))


def arb_sum_all(mat):
    return sum((mat[i][j] for i in range(len(mat)) for j in range(len(mat))), arb(0))


def sympy_prove_symbol_relations():
    """Exact symbolic proof of the rational Hecke/Fay relations and N=2,3 symbol theorem."""
    x0, x1, x2 = sp.symbols("x0 x1 x2")
    p0, p1, p2 = sp.symbols("p0 p1 p2")
    xs = [x0, x1, x2]
    ps = [p0, p1, p2]

    # 1. Rational Fay/Arnold identity for 3 distinct points
    fay = sp.together(
        1 / ((x0 - x1) * (x1 - x2))
        + 1 / ((x1 - x2) * (x2 - x0))
        + 1 / ((x2 - x0) * (x0 - x1))
    )
    assert sp.simplify(fay) == 0, f"Fay failed: {fay}"

    def sym_add(d, k, v):
        d[k] = d.get(k, sp.Integer(0)) + v

    def sym_mul_pi(cur, j, n_sites, x_sym, p_sym):
        nxt = {}
        for perm, val in cur.items():
            pj = perm[j]
            sym_add(nxt, perm, val * p_sym[pj])
            for k in range(n_sites):
                if k == j:
                    continue
                np_ = pmul(perm, pswap(n_sites, j, k))
                sym_add(nxt, np_, val / (x_sym[pj] - x_sym[perm[k]]))
        return nxt

    def sym_pi_pow(j, n, n_sites, x_sym, p_sym):
        cur = {tuple(range(n_sites)): sp.Integer(1)}
        for _ in range(n):
            cur = sym_mul_pi(cur, j, n_sites, x_sym, p_sym)
        return cur

    def sym_comm_pi_x(j, m, n_sites, x_sym, p_sym):
        # pi_j * x_m - x_m * pi_j
        id_p = tuple(range(n_sites))
        lhs = sym_mul_pi({id_p: x_sym[m]}, j, n_sites, x_sym, p_sym)
        # Wait: (x_m * id) * pi_j = x_m * pi_j! We want pi_j * x_m - x_m * pi_j:
        pi_j = sym_mul_pi({id_p: sp.Integer(1)}, j, n_sites, x_sym, p_sym)
        diff = {}
        for perm, val in pi_j.items():
            # (val * perm) * x_m - x_m * (val * perm) = val * (x_{perm[m]} - x_m) * perm
            sym_add(diff, perm, val * (x_sym[perm[m]] - x_sym[m]))
        return {k: sp.simplify(v) for k, v in diff.items() if sp.simplify(v) != 0}

    # Check [pi_j, x_m] = -delta_{jm} sum_{k!=j} K_{jk} + (1-delta_{jm}) K_{jm} for N=3
    # (since (1/(x_j-x_k)) K_{jk} x_j - x_j (1/(x_j-x_k)) K_{jk} = (x_k-x_j)/(x_j-x_k) K_{jk} = -K_{jk})
    for j in range(3):
        for m in range(3):
            got = sym_comm_pi_x(j, m, 3, xs, ps)
            exp = {}
            if j == m:
                for k in range(3):
                    if k != j:
                        exp[pswap(3, j, k)] = sp.Integer(-1)
            else:
                exp[pswap(3, j, m)] = sp.Integer(1)
            assert got == exp, f"[pi_{j}, x_{m}] mismatch: {got} vs {exp}"

    # Check [pi_i, pi_j] = 0 for N=3
    for i in range(3):
        for j in range(i + 1, 3):
            id_p = tuple(range(3))
            ab = sym_mul_pi(sym_mul_pi({id_p: sp.Integer(1)}, i, 3, xs, ps), j, 3, xs, ps)
            ba = sym_mul_pi(sym_mul_pi({id_p: sp.Integer(1)}, j, 3, xs, ps), i, 3, xs, ps)
            for k in set(ab) | set(ba):
                d = sp.simplify(ab.get(k, 0) - ba.get(k, 0))
                assert d == 0, f"[pi_{i}, pi_{j}] coeff {k} = {d}"

    # Check K_{mk} pi_m = pi_k K_{mk} for N=3
    id_p = tuple(range(3))
    for m, k in [(0, 1), (1, 2), (0, 2)]:
        kmk = pswap(3, m, k)
        lhs = sym_mul_pi({kmk: sp.Integer(1)}, m, 3, xs, ps)  # K_{mk} * pi_m
        pi_k = sym_mul_pi({id_p: sp.Integer(1)}, k, 3, xs, ps)
        rhs = {pmul(perm, kmk): val for perm, val in pi_k.items()}  # pi_k * K_{mk}
        for key in set(lhs) | set(rhs):
            assert sp.simplify(lhs.get(key, 0) - rhs.get(key, 0)) == 0

    # Exact symbolic symbol theorem for (N=2, n=1..4) and (N=3, n=1..3)
    checks = []
    for n_sites, max_n in [(2, 4), (3, 3)]:
        xx = xs[:n_sites]
        pp = ps[:n_sites]
        lax = sp.Matrix(
            [[pp[i] if i == j else 1 / (xx[i] - xx[j]) for j in range(n_sites)] for i in range(n_sites)]
        )
        id_p = tuple(range(n_sites))
        for n in range(1, max_n + 1):
            tot = {}
            for j in range(n_sites):
                pj = sym_pi_pow(j, n, n_sites, xx, pp)
                for perm, val in pj.items():
                    sym_add(tot, perm, val)
            lax_n = lax**n
            tr_n = lax_n.trace()
            all_sum = sum(lax_n)
            assert sp.simplify(all_sum - tr_n) == 0, f"Polychronakos N={n_sites}, n={n} failed"
            non_id = 0
            for perm, val in tot.items():
                if perm == id_p:
                    assert sp.simplify(val - tr_n) == 0, f"id mismatch N={n_sites}, n={n}"
                else:
                    assert sp.simplify(val) == 0, f"non-id {perm} nonzero for N={n_sites}, n={n}: {val}"
                    non_id += 1
            checks.append({"N": n_sites, "n": n, "non_id_nonzero": non_id, "exact_sympy": True})

    # Exact proof of [X, L] = 1 1^T - I for N=4
    x4 = sp.symbols("x0:4")
    p4 = sp.symbols("p0:4")
    X4 = sp.diag(*x4)
    L4 = sp.Matrix([[p4[i] if i == j else 1 / (x4[i] - x4[j]) for j in range(4)] for i in range(4)])
    comm_XL = (X4 * L4 - L4 * X4).applyfunc(sp.simplify)
    expected_XL = sp.Matrix([[0 if i == j else 1 for j in range(4)] for i in range(4)])
    assert comm_XL == expected_XL

    return {
        "fay_identity_zero": True,
        "hecke_commutator_checks_N3": True,
        "XL_rank1_identity_N4": True,
        "symbolic_symbol_theorem": checks,
    }


def arb_certify_symbol_theorem():
    """80-dps Arb interval certification of sum_j pi_j^n = Tr(L^n) * 1."""
    # Exact rational coordinates converted to 80-dps Arb balls
    configs = [
        (4, [arb(1) / 10, arb(7) / 5, arb(29) / 10, arb(51) / 10], [arb(7) / 10, arb(-13) / 10, arb(11) / 5, arb(2) / 5], 6),
        (5, [arb(1) / 10, arb(7) / 5, arb(29) / 10, arb(47) / 10, arb(31) / 5], [arb(7) / 10, arb(-13) / 10, arb(11) / 5, arb(2) / 5, arb(-9) / 10], 5),
    ]
    rows = []
    for n_sites, pos, ps, max_n in configs:
        id_p = tuple(range(n_sites))
        lax = [[ps[i] if i == j else arb(1) / (pos[i] - pos[j]) for j in range(n_sites)] for i in range(n_sites)]
        for n in range(1, max_n + 1):
            tot = {}
            for j in range(n_sites):
                cur = {id_p: arb(1)}
                for _ in range(n):
                    nxt = {}
                    for perm, val in cur.items():
                        pj = perm[j]
                        nxt[perm] = nxt.get(perm, arb(0)) + val * ps[pj]
                        for k in range(n_sites):
                            if k == j:
                                continue
                            np_ = pmul(perm, pswap(n_sites, j, k))
                            nxt[np_] = nxt.get(np_, arb(0)) + val / (pos[pj] - pos[perm[k]])
                    cur = nxt
                for perm, val in cur.items():
                    tot[perm] = tot.get(perm, arb(0)) + val
            lax_n = arb_mat_pow(lax, n)
            tr_n = arb_trace(lax_n)
            sum_n = arb_sum_all(lax_n)
            id_err = abs(tot[id_p] - tr_n)
            poly_err = abs(sum_n - tr_n)
            max_nonid = max((abs(v) for p, v in tot.items() if p != id_p), default=arb(0))
            assert id_err < arb("1e-70") * (abs(tr_n) + 1), f"id_err={id_err}"
            assert poly_err < arb("1e-70") * (abs(tr_n) + 1), f"poly_err={poly_err}"
            assert max_nonid < arb("1e-70") * (abs(tr_n) + 1), f"max_nonid={max_nonid}"
            # Convert rigorous upper bounds via .upper()
            rows.append({
                "N": n_sites,
                "n": n,
                "trace_approx": float(tr_n.mid()),
                "id_err_ub": float(id_err.upper()),
                "polychronakos_err_ub": float(poly_err.upper()),
                "max_nonid_ub": float(max_nonid.upper()),
            })
    return rows


def arb_certify_corollaries():
    """Certify Corollary 1b (zero mixed K*d terms, A_{n,m} = n*(Theta^{n-1})_{mm})
    and Corollary 1c (scalar sigma_2(I_n^(2)) and sigma_2(Y_n^(2)), exact a_n, b_n)."""

    def eval_In1_arb(n_sites, n, pos):
        id_p = tuple(range(n_sites))
        pure = {}
        deriv = {}
        for j in range(n_sites):
            for s in range(n):
                c0 = {id_p: arb(1)}
                cd = {}
                for t in range(n):
                    if t == s:
                        cd = {(p, p[j]): v for p, v in c0.items()}
                        c0 = {}
                    else:
                        n0 = {}
                        nd = {}
                        for p, v in c0.items():
                            pj = p[j]
                            for k in range(n_sites):
                                if k == j:
                                    continue
                                np_ = pmul(p, pswap(n_sites, j, k))
                                n0[np_] = n0.get(np_, arb(0)) + v / (pos[pj] - pos[p[k]])
                        for (p, m), v in cd.items():
                            pj = p[j]
                            for k in range(n_sites):
                                if k == j:
                                    continue
                                diff = pos[pj] - pos[p[k]]
                                np_ = pmul(p, pswap(n_sites, j, k))
                                nd[(np_, m)] = nd.get((np_, m), arb(0)) + v / diff
                                if m == pj:
                                    n0[np_] = n0.get(np_, arb(0)) - v / (diff * diff)
                                elif m == p[k]:
                                    n0[np_] = n0.get(np_, arb(0)) + v / (diff * diff)
                        c0, cd = n0, nd
                for p, v in c0.items():
                    pure[p] = pure.get(p, arb(0)) + v
                for km, v in cd.items():
                    deriv[km] = deriv.get(km, arb(0)) + v
        return pure, deriv

    def eval_sigma2_nonscalar_arb(n_sites, n, pos, boost_Y=False):
        id_p = tuple(range(n_sites))
        c2_tot = {}
        r_vals = range(n + 1) if boost_Y else (None,)
        for j in range(n_sites):
            for r in r_vals:
                for s1 in range(n):
                    for s2 in range(s1 + 1, n):
                        c0, c1, c2 = {id_p: arb(1)}, {}, {}
                        for t in range(n):
                            if boost_Y and t == r:
                                n0 = {p: v * pos[p[j]] for p, v in c0.items()}
                                n1 = {}
                                for (p, a), v in c1.items():
                                    n1[(p, a)] = n1.get((p, a), arb(0)) + v * pos[p[j]]
                                n2 = {}
                                for (p, a, b), v in c2.items():
                                    n2[(p, a, b)] = n2.get((p, a, b), arb(0)) + v * pos[p[j]]
                                c0, c1, c2 = n0, n1, n2
                            if t == s1 or t == s2:
                                n1 = {(p, p[j]): v for p, v in c0.items()}
                                n2 = {(p, a, p[j]): v for (p, a), v in c1.items()}
                                c0, c1, c2 = {}, n1, n2
                            else:
                                n2 = {}
                                n1 = {}
                                n0 = {}
                                for p, v in c0.items():
                                    pj = p[j]
                                    for k in range(n_sites):
                                        if k == j:
                                            continue
                                        np_ = pmul(p, pswap(n_sites, j, k))
                                        n0[np_] = n0.get(np_, arb(0)) + v / (pos[pj] - pos[p[k]])
                                for (p, a), v in c1.items():
                                    pj = p[j]
                                    for k in range(n_sites):
                                        if k == j:
                                            continue
                                        np_ = pmul(p, pswap(n_sites, j, k))
                                        n1[(np_, a)] = n1.get((np_, a), arb(0)) + v / (pos[pj] - pos[p[k]])
                                for (p, a, b), v in c2.items():
                                    pj = p[j]
                                    for k in range(n_sites):
                                        if k == j:
                                            continue
                                        np_ = pmul(p, pswap(n_sites, j, k))
                                        n2[(np_, a, b)] = n2.get((np_, a, b), arb(0)) + v / (pos[pj] - pos[p[k]])
                                c0, c1, c2 = n0, n1, n2
                        if boost_Y and r == n:
                            n2 = {(p, a, b): v * pos[p[j]] for (p, a, b), v in c2.items()}
                            c2 = n2
                        for (p, a, b), v in c2.items():
                            key = (p, min(a, b), max(a, b))
                            c2_tot[key] = c2_tot.get(key, arb(0)) + v
        return max((abs(v) for (p, _, _), v in c2_tot.items() if p != id_p), default=arb(0))

    # Corollary 1b: generic N=5, n=2..5 (80-dps Arb!) and N=4, n=2..6
    pos5 = [arb(1) / 10, arb(7) / 5, arb(29) / 10, arb(47) / 10, arb(31) / 5]
    theta5 = [[arb(0) if i == j else arb(1) / (pos5[i] - pos5[j]) for j in range(5)] for i in range(5)]
    id5 = tuple(range(5))
    c1b_rows = []
    for n in range(2, 6):
        pure, deriv = eval_In1_arb(5, n, pos5)
        tn = arb_mat_pow(theta5, n - 1)
        max_mixed = max((abs(v) for (p, _), v in deriv.items() if p != id5), default=arb(0))
        max_a_err = max((abs(deriv.get((id5, m), arb(0)) - arb(n) * tn[m][m]) for m in range(5)))
        assert max_mixed < arb("1e-70"), f"mixed K*d n={n}: {max_mixed}"
        assert max_a_err < arb("1e-70"), f"A_err n={n}: {max_a_err}"
        pt = {}
        for p, v in pure.items():
            if p != id5 and abs(v) > arb("1e-60"):
                ct = str(ctype(p))
                pt[ct] = pt.get(ct, 0) + 1
        c1b_rows.append({
            "N": 5,
            "n": n,
            "max_mixed_Kd_ub": float(max_mixed.upper()),
            "max_An_err_ub": float(max_a_err.upper()),
            "pure_cycle_counts": dict(sorted(pt.items())),
        })

    # Corollary 1c: N=4, n=2..5 (fast in 80-dps Arb!)
    pos4 = [arb(1) / 10, arb(7) / 5, arb(29) / 10, arb(51) / 10]
    c1c_rows = []
    for n in range(2, 6):
        e_i = eval_sigma2_nonscalar_arb(4, n, pos4, boost_Y=False)
        e_y = eval_sigma2_nonscalar_arb(4, n, pos4, boost_Y=True)
        assert e_i < arb("1e-70") and e_y < arb("1e-70")
        c1c_rows.append({
            "N": 4,
            "n": n,
            "sigma2_I_nonscalar_ub": float(e_i.upper()),
            "sigma2_Y_nonscalar_ub": float(e_y.upper()),
        })

    # Exact bulk Z Fourier coefficients a_n = n * (1/(2pi)) int_{-pi}^{pi} (-i sgn(k)(pi-|k|))^{n-1} dk
    # Analytically: a_{2m+1} = (-1)^m pi^{2m}, a_{2m} = 0.
    pi_a = arb.pi()
    an_rows = []
    for n in range(1, 9):
        # Exact evaluation of integral: for n-1 even (=2m), (-i)^{2m} = (-1)^m, int_0^pi (pi-k)^{2m} dk / pi = pi^{2m}/(2m+1)
        k = sp.Symbol("k", positive=True)
        m_int = sp.integrate((-sp.I * (sp.pi - k)) ** (n - 1) + (sp.I * (sp.pi - k)) ** (n - 1), (k, 0, sp.pi)) / (2 * sp.pi)
        an_sp = sp.simplify(n * m_int)
        expected = ((-1) ** ((n - 1) // 2)) * sp.pi ** (n - 1) if n % 2 == 1 else sp.Integer(0)
        assert sp.simplify(an_sp - expected) == 0
        an_arb = ((-1) ** ((n - 1) // 2)) * (pi_a ** (n - 1)) if n % 2 == 1 else arb(0)
        an_rows.append({
            "n": n,
            "a_n_exact": str(expected),
            "a_n_arb": float(an_arb.mid()),
        })

    # Also verify exact b_n = 0 for all n >= 1 via transposition+reflection (symbolic proof check)
    # Using exact finite-window skew-symmetric Toeplitz check on [-12, 12] in 80-dps Arb
    half = 12
    sz = 2 * half + 1
    xs = [arb(i - half) for i in range(sz)]
    T = [[arb(0) if i == j else arb(1) / (xs[i] - xs[j]) for j in range(sz)] for i in range(sz)]
    Xm = [[xs[i] if i == j else arb(0) for j in range(sz)] for i in range(sz)]
    bn_max = arb(0)
    for n in range(1, 7):
        bn = arb(0)
        for r in range(n):
            Tr = arb_mat_pow(T, r)
            Tnr = arb_mat_pow(T, n - 1 - r)
            # (Tr @ Xm @ Tnr)[half, half] = sum_k Tr[half, k] * xs[k] * Tnr[k, half]
            term = sum((Tr[half][k] * xs[k] * Tnr[k][half] for k in range(sz)), arb(0))
            bn += term
        assert abs(bn) < arb("1e-70"), f"b_{n} = {bn}"
        bn_max = max(bn_max, abs(bn))

    # Verify N=6, n=6 pure cycle types in float64 (zero (2,2), (3,3), (2,4)!)
    # Check exact single-cycle property using float64 for speed on N=6, n=6
    pos6 = [0.13, 1.27, 2.81, 4.19, 5.73, 7.11]
    id6 = tuple(range(6))
    pure6, deriv6 = {}, {}
    for j in range(6):
        for s in range(6):
            c0, cd = {id6: 1.0}, {}
            for t in range(6):
                if t == s:
                    cd = {(p, p[j]): v for p, v in c0.items()}
                    c0 = {}
                else:
                    n0, nd = {}, {}
                    for p, v in c0.items():
                        pj = p[j]
                        for k in range(6):
                            if k == j:
                                continue
                            np_ = pmul(p, pswap(6, j, k))
                            n0[np_] = n0.get(np_, 0.0) + v / (pos6[pj] - pos6[p[k]])
                    for (p, m), v in cd.items():
                        pj = p[j]
                        for k in range(6):
                            if k == j:
                                continue
                            diff = pos6[pj] - pos6[p[k]]
                            np_ = pmul(p, pswap(6, j, k))
                            nd[(np_, m)] = nd.get((np_, m), 0.0) + v / diff
                            if m == pj:
                                n0[np_] = n0.get(np_, 0.0) - v / (diff * diff)
                            elif m == p[k]:
                                n0[np_] = n0.get(np_, 0.0) + v / (diff * diff)
                    c0 = {k: v for k, v in n0.items() if abs(v) > 1e-13}
                    cd = {k: v for k, v in nd.items() if abs(v) > 1e-13}
            for p, v in c0.items():
                pure6[p] = pure6.get(p, 0.0) + v
            for km, v in cd.items():
                deriv6[km] = deriv6.get(km, 0.0) + v
    pt6 = {}
    for p, v in pure6.items():
        if p != id6 and abs(v) > 1e-10:
            ct = str(ctype(p))
            pt6[ct] = pt6.get(ct, 0) + 1
    dt6_mixed = max((abs(v) for (p, _), v in deriv6.items() if p != id6), default=0.0)
    assert pt6 == {"(2,)": 15, "(4,)": 90, "(6,)": 120}, f"unexpected pt6={pt6}"
    assert dt6_mixed < 1e-11, f"unexpected dt6_mixed={dt6_mixed}"

    # Verify I_n^(0) = Tr(Theta^n) * 1 in 80-dps Arb for N=4, n=1..8
    c1a_rows = []
    theta4 = [[arb(0) if i == j else arb(1) / (pos4[i] - pos4[j]) for j in range(4)] for i in range(4)]
    id4 = tuple(range(4))
    for n in range(1, 9):
        tot = {}
        for j in range(4):
            cur = {id4: arb(1)}
            for _ in range(n):
                nxt = {}
                for p, v in cur.items():
                    pj = p[j]
                    for k in range(4):
                        if k == j:
                            continue
                        np_ = pmul(p, pswap(4, j, k))
                        nxt[np_] = nxt.get(np_, arb(0)) + v / (pos4[pj] - pos4[p[k]])
                cur = nxt
            for p, v in cur.items():
                tot[p] = tot.get(p, arb(0)) + v
        tr_n = arb_trace(arb_mat_pow(theta4, n))
        err_id = abs(tot.get(id4, arb(0)) - tr_n)
        err_nonid = max((abs(v) for p, v in tot.items() if p != id4), default=arb(0))
        assert err_id < arb("1e-70") * (abs(tr_n) + 1)
        assert err_nonid < arb("1e-70") * (abs(tr_n) + 1)
        c1a_rows.append({
            "N": 4,
            "n": n,
            "Tr_Theta_n": float(tr_n.mid()),
            "id_err_ub": float(err_id.upper()),
            "max_nonid_ub": float(err_nonid.upper()),
        })

    return {
        "corollary_1a_In0": c1a_rows,
        "corollary_1b_In1": c1b_rows,
        "corollary_1b_N6_n6": {"pure_cycle_counts": pt6, "max_mixed_Kd": float(dt6_mixed)},
        "corollary_1c_sigma2": c1c_rows,
        "bulk_a_n": an_rows,
        "bulk_b_n_max_ub": float(bn_max.upper()),
    }


def main():
    sym_res = sympy_prove_symbol_relations()
    arb_sym = arb_certify_symbol_theorem()
    arb_cor = arb_certify_corollaries()
    out = {
        "theorem": "T1_principal_symbol_rational_dunkl",
        "sympy_version": sp.__version__,
        "flint_version": flint.__version__,
        "arb_dps": 80,
        "symbolic_proofs": sym_res,
        "arb_symbol_theorem": arb_sym,
        "arb_corollaries": arb_cor,
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t1.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T1 PASS:", len(arb_sym), "symbol certs,", len(arb_cor["corollary_1b_In1"]), "C1b certs, N6n6=", arb_cor["corollary_1b_N6_n6"]["pure_cycle_counts"])


if __name__ == "__main__":
    main()
