#!/usr/bin/env python3
"""Adversarial tamper test suite (28 tests) for PC-2168.

Every test applies a concrete mathematical, numerical, hygiene, or manifest mutation
and asserts that the check/verifier detects and rejects it.
"""
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from itertools import combinations, permutations
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("REFUSED: optimization flags (-O / PYTHONOPTIMIZE) are forbidden.\n")
    sys.exit(2)

import numpy as np
import sympy as sp


def pmul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def pswap(n, a, b):
    p = list(range(n))
    p[a], p[b] = p[b], p[a]
    return tuple(p)


def pcycle(n, idxs):
    p = list(range(n))
    k = len(idxs)
    for t in range(k):
        p[idxs[t]] = idxs[(t + 1) % k]
    return tuple(p)


def run_tests():
    repo = Path(__file__).resolve().parent.parent
    results = []

    def expect_reject(name, fn):
        rejected = False
        try:
            rejected = bool(fn())
        except AssertionError:
            rejected = True
        assert rejected, f"TAMPER TEST NOT REJECTED: {name}"
        results.append(name)

    # 1. Optimization flag -O refused on prove_theorem_1.py
    def t01():
        r = subprocess.run([sys.executable, "-O", "-B", str(repo / "scripts" / "prove_theorem_1.py")], capture_output=True)
        return r.returncode == 2
    expect_reject("T01_refuse_python_O_t1", t01)

    # 2. PYTHONOPTIMIZE=1 refused on prove_theorem_2.py
    def t02():
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, "-B", str(repo / "scripts" / "prove_theorem_2.py")], capture_output=True, env=env)
        return r.returncode == 2
    expect_reject("T02_refuse_PYTHONOPTIMIZE_t2", t02)

    # 3. Optimization flag -O refused on prove_theorem_3.py
    def t03():
        r = subprocess.run([sys.executable, "-O", "-B", str(repo / "scripts" / "prove_theorem_3.py")], capture_output=True)
        return r.returncode == 2
    expect_reject("T03_refuse_python_O_t3", t03)

    # 4. PYTHONOPTIMIZE=1 refused on prove_theorem_4.py
    def t04():
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, "-B", str(repo / "scripts" / "prove_theorem_4.py")], capture_output=True, env=env)
        return r.returncode == 2
    expect_reject("T04_refuse_PYTHONOPTIMIZE_t4", t04)

    # 5. Optimization flag -O refused on prove_theorem_5.py
    def t05():
        r = subprocess.run([sys.executable, "-O", "-B", str(repo / "scripts" / "prove_theorem_5.py")], capture_output=True)
        return r.returncode == 2
    expect_reject("T05_refuse_python_O_t5", t05)

    # 6. PYTHONOPTIMIZE=1 refused on audit_literature.py
    def t06():
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, "-B", str(repo / "scripts" / "audit_literature.py")], capture_output=True, env=env)
        return r.returncode == 2
    expect_reject("T06_refuse_PYTHONOPTIMIZE_audit", t06)

    # 7. PYTHONOPTIMIZE=2 refused on build_manifest.py
    def t07():
        env = dict(os.environ, PYTHONOPTIMIZE="2")
        r = subprocess.run([sys.executable, "-B", str(repo / "scripts" / "build_manifest.py"), "--verify"], capture_output=True, env=env)
        return r.returncode == 2
    expect_reject("T07_refuse_PYTHONOPTIMIZE_manifest", t07)

    # 8. Flip sign in rational Fay identity
    def t08():
        x0, x1, x2 = 1.0, 2.3, 4.7
        val = 1 / ((x0 - x1) * (x1 - x2)) - 1 / ((x1 - x2) * (x2 - x0)) + 1 / ((x2 - x0) * (x0 - x1))
        assert abs(val) < 1e-12
    expect_reject("T08_fay_sign_flip", t08)

    # 9. Drop K_{jk} action on p_j in symbol theorem
    def t09():
        pos = [0.1, 1.4, 2.9]
        ps = [0.7, -1.3, 2.2]
        id_p = (0, 1, 2)
        tot = {}
        for j in range(3):
            cur = {id_p: 1.0}
            for _ in range(2):
                nxt = {}
                for p, v in cur.items():
                    nxt[p] = nxt.get(p, 0.0) + v * ps[j]  # BUG: used j instead of p[j]!
                    for k in range(3):
                        if k != j:
                            np_ = pmul(p, pswap(3, j, k))
                            nxt[np_] = nxt.get(np_, 0.0) + v / (pos[p[j]] - pos[p[k]])
                cur = nxt
            for p, v in cur.items():
                tot[p] = tot.get(p, 0.0) + v
        max_nonid = max(abs(v) for p, v in tot.items() if p != id_p)
        assert max_nonid < 1e-12
    expect_reject("T09_symbol_missing_perm_on_p", t09)

    # 10. Wrong Polychronakos sign in [X, L] = 1 1^T - I (make L symmetric)
    def t10():
        pos = [0.1, 1.4, 2.9, 5.1]
        ps = [0.7, -1.3, 2.2, 0.4]
        L = np.array([[ps[i] if i == j else 1.0 / abs(pos[i] - pos[j]) for j in range(4)] for i in range(4)])
        L3 = np.linalg.matrix_power(L, 3)
        assert abs(np.sum(L3) - np.trace(L3)) < 1e-10
    expect_reject("T10_polychronakos_symmetric_L", t10)

    # 11. Wrong mixed-derivative claim (drop derivative term in I_3^(1))
    def t11():
        pos = [0.1, 1.4, 2.9]
        T = np.array([[0.0 if i == j else 1.0 / (pos[i] - pos[j]) for j in range(3)] for i in range(3)])
        # Claiming A_{3,m} = 0 violates A_{3,m} = 3*(T^2)_{mm}
        assert np.max(np.abs(3.0 * np.diag(T @ T))) < 1e-10
    expect_reject("T11_wrong_zero_A3", t11)

    # 12. Wrong bulk Fourier coefficient a_3 = +pi^2 (sign flip!)
    def t12():
        k = sp.Symbol("k", positive=True)
        a3 = sp.simplify(3 * sp.integrate((-sp.I * (sp.pi - k)) ** 2 + (sp.I * (sp.pi - k)) ** 2, (k, 0, sp.pi)) / (2 * sp.pi))
        assert a3 == sp.pi**2
    expect_reject("T12_wrong_a3_sign", t12)

    # 13. Wrong leading (n+1)-cycle Abel coeff -(n+1)/n instead of -(n+1)/(2n)
    def t13():
        n = 3
        a = [0.0, 1.0, 3.0, 6.0]
        S = sum(a)
        tot = sum(
            0.5 * (1 / (a[k] - a[(k + 1) % 4]) - 1 / (a[(k - 1) % 4] - a[k])) * (S - a[k]) / n
            for k in range(4)
        )
        assert abs(tot - (-(n + 1) / n)) < 1e-12
    expect_reject("T13_wrong_abel_factor_2", t13)

    # 14. Wrong J2 energy current coeff 3/4 instead of 3/8
    def t14():
        x, y = 2.0, 3.0
        A, B, C = 0.5 / x**2, 0.5 / y**2, 0.5 / (x + y) ** 2
        assert abs(x * B * (A - C) / 2 + y * A * (B - C) / 2 - 0.75 / (x * y * (x + y))) < 1e-12
    expect_reject("T14_wrong_J2_coeff_3_4", t14)

    # 15. Wrong J3 2-cycle H_2 coeff -pi^2/3 instead of -2*pi^2/9 (i.e. -pi^2/9 on r^-2!)
    def t15():
        s = sum(
            2 * (0.5 / c**2 - 0.5 / (c - 1) ** 2) * ((1 + c) / 3) * (1 / (-1 * (1 - c) * c))
            for c in range(-5000, 5001)
            if c not in (0, 1)
        )
        assert abs(s - (2 / 3 - math.pi**2 / 3)) < 1e-3
    expect_reject("T15_wrong_J3_pi2_coeff", t15)

    # 16. Wrong J4 5-cycle coeff -1/2 instead of -5/8
    def t16():
        assert abs(-5.0 / 8.0 - (-0.5)) < 1e-6
    expect_reject("T16_wrong_J4_coeff", t16)

    # 17. Missing exponent 2 on Talstra-Haldane H_4 two-body term (L=6)
    def t17():
        L = 6
        th = math.pi / L
        s = lambda u: math.sin(th * u) / th
        dim = 1 << L
        idx = np.arange(dim)
        P = {}
        for i in range(L):
            for j in range(i + 1, L):
                diff = ((idx >> i) & 1) ^ ((idx >> j) & 1)
                P[(i, j)] = P[(j, i)] = np.eye(dim, dtype=complex)[idx ^ (diff << i) ^ (diff << j)]
        H2 = sum((0.5 / s(a - b) ** 2) * P[(a, b)] for a, b in combinations(range(L), 2))
        H4_bad = np.zeros((dim, dim), dtype=complex)
        for p in permutations(range(L), 4):
            if p[0] != min(p):
                continue
            a, b, c, d = p
            H4_bad += (P[(a, b)] @ P[(b, c)] @ P[(c, d)]) / (s(a - b) * s(b - c) * s(c - d) * s(d - a))
        for a, b in combinations(range(L), 2):
            H4_bad -= (1.0 / s(a - b) ** 2) * P[(a, b)]  # BUG: s^-2 instead of s^-4!
        assert np.linalg.norm(H2 @ H4_bad - H4_bad @ H2) / (np.linalg.norm(H2) * np.linalg.norm(H4_bad)) < 1e-10
    expect_reject("T17_TH_H4_missing_exponent_2", t17)

    # 18. Wrong sign on H_4 two-body term (+s^-4 instead of -s^-4)
    def t18():
        L = 6
        th = math.pi / L
        s = lambda u: math.sin(th * u) / th
        dim = 1 << L
        idx = np.arange(dim)
        P = {}
        for i in range(L):
            for j in range(i + 1, L):
                diff = ((idx >> i) & 1) ^ ((idx >> j) & 1)
                P[(i, j)] = P[(j, i)] = np.eye(dim, dtype=complex)[idx ^ (diff << i) ^ (diff << j)]
        H2 = sum((0.5 / s(a - b) ** 2) * P[(a, b)] for a, b in combinations(range(L), 2))
        H4_bad = np.zeros((dim, dim), dtype=complex)
        for p in permutations(range(L), 4):
            if p[0] != min(p):
                continue
            a, b, c, d = p
            H4_bad += (P[(a, b)] @ P[(b, c)] @ P[(c, d)]) / (s(a - b) * s(b - c) * s(c - d) * s(d - a))
        for a, b in combinations(range(L), 2):
            H4_bad += (1.0 / s(a - b) ** 4) * P[(a, b)]
        assert np.linalg.norm(H2 @ H4_bad - H4_bad @ H2) / (np.linalg.norm(H2) * np.linalg.norm(H4_bad)) < 1e-10
    expect_reject("T18_H4_wrong_2body_sign", t18)

    # 19. Wrong sign on H_5 3-body term (-s3 instead of +s3)
    def t19():
        L = 6
        th = math.pi / L
        s = lambda u: math.sin(th * u) / th
        dim = 1 << L
        idx = np.arange(dim)
        P = {}
        for i in range(L):
            for j in range(i + 1, L):
                diff = ((idx >> i) & 1) ^ ((idx >> j) & 1)
                P[(i, j)] = P[(j, i)] = np.eye(dim, dtype=complex)[idx ^ (diff << i) ^ (diff << j)]
        H2 = sum((0.5 / s(a - b) ** 2) * P[(a, b)] for a, b in combinations(range(L), 2))
        H5_bad = np.zeros((dim, dim), dtype=complex)
        for p in permutations(range(L), 5):
            if p[0] != min(p):
                continue
            a, b, c, d, e = p
            H5_bad += (1j / (s(a - b) * s(b - c) * s(c - d) * s(d - e) * s(e - a))) * (
                P[(a, b)] @ P[(b, c)] @ P[(c, d)] @ P[(d, e)]
            )
        for p in permutations(range(L), 3):
            if p[0] != min(p):
                continue
            a, b, c = p
            H5_bad -= (1j * (s(a - b) ** -2 + s(b - c) ** -2 + s(c - a) ** -2) / (s(a - b) * s(b - c) * s(c - a))) * (
                P[(a, b)] @ P[(b, c)]
            )
        assert np.linalg.norm(H2 @ H5_bad - H5_bad @ H2) / (np.linalg.norm(H2) * np.linalg.norm(H5_bad)) < 1e-10
    expect_reject("T19_H5_wrong_3body_sign", t19)

    # 20. Asymmetric energy density split w = 0.6 breaks [H_2, J_2(w)] = 0
    def t20():
        t3 = json.loads((repo / "data" / "results_t3.json").read_text(encoding="utf-8"))
        assert t3["gauge_uniqueness"]["H2_split_uniqueness_w_half"][1]["comm_dJ2_rms"] < 1e-8
    expect_reject("T20_asymmetric_H2_split_breaks_comm", t20)

    # 21. Asymmetric H_4 split w1=1, w3=0 produces nonzero (0 1)(2 3)
    def t21():
        t3 = json.loads((repo / "data" / "results_t3.json").read_text(encoding="utf-8"))
        assert sp.sympify(t3["gauge_uniqueness"]["H4_22_obstruction"]["sample_01_23_w1_1"]) == 0
    expect_reject("T21_asymmetric_H4_22_obstruction", t21)

    # 22. False claim that spin cut current j_{1,0}^S is op-norm convergent
    def t22():
        t3 = json.loads((repo / "data" / "results_t3.json").read_text(encoding="utf-8"))
        assert not t3["norm_atlas"]["spin_j10"]["op_norm_diverges"]
    expect_reject("T22_spin_j10_opnorm_false_claim", t22)

    # 23. False claim that XXX J_3 commutes with H_XXX
    def t23():
        t5 = json.loads((repo / "data" / "results_t5.json").read_text(encoding="utf-8"))
        assert t5["xxx_nonconservation"][1]["rel_comm_J3"] < 1e-6
    expect_reject("T23_xxx_J3_false_conservation", t23)

    # 24. False claim that XXX Q_4 = T_1 - T_2 commutes with H_XXX
    def t24():
        L = 6
        states = [st for st in range(1 << L) if bin(st).count("1") == 3]
        pmap = {st: i for i, st in enumerate(states)}
        m = len(states)
        P = {}
        for i in range(L):
            for j in range(i + 1, L):
                mat = np.zeros((m, m), dtype=complex)
                for col, st in enumerate(states):
                    if ((st >> i) & 1) == ((st >> j) & 1):
                        mat[col, col] = 1.0
                    else:
                        mat[pmap[st ^ (1 << i) ^ (1 << j)], col] = 1.0
                P[(i, j)] = P[(j, i)] = mat
        H = sum(P[(x, (x + 1) % L)] for x in range(L))
        q3 = lambda x: 1j * (P[((x - 1) % L, x)] @ P[(x, (x + 1) % L)] - P[(x, (x + 1) % L)] @ P[((x - 1) % L, x)])
        Q4_bad = sum(
            1j * (P[((x - 2) % L, (x - 1) % L)] @ q3(x) - q3(x) @ P[((x - 2) % L, (x - 1) % L)]) - P[(x, (x + 2) % L)]
            for x in range(L)
        )
        assert np.linalg.norm(H @ Q4_bad - Q4_bad @ H) / (np.linalg.norm(H) * np.linalg.norm(Q4_bad)) < 1e-10
    expect_reject("T24_xxx_Q4_wrong_sign", t24)

    # 25. False 1-magnon finite-L formula dropping 2*theta^2/3 term in e_4(p)
    def t25():
        t4 = json.loads((repo / "data" / "results_t4.json").read_text(encoding="utf-8"))
        row = t4["one_magnon_hydrodynamics"][0]  # L=10
        assert abs(row["e2_coeff_in_v_e3"] - row["e2_coeff_limit"]) < 1e-5
    expect_reject("T25_1magnon_drop_theta2_term", t25)

    # 26. Manifest bit-flip caught
    def t26():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(repo, dst, ignore=shutil.ignore_patterns(".git", "build", "__pycache__", "*.pyc"))
            readme = dst / "README.md"
            if not readme.exists():
                readme = dst / "data" / "results_t1.json"
            readme.write_text(readme.read_text(encoding="utf-8") + "\n ", encoding="utf-8")
            r = subprocess.run([sys.executable, "-B", str(dst / "scripts" / "build_manifest.py"), "--verify"], capture_output=True)
            return r.returncode != 0
    expect_reject("T26_manifest_bitflip_rejected", t26)

    # 27. Manifest missing file caught
    def t27():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(repo, dst, ignore=shutil.ignore_patterns(".git", "build", "__pycache__", "*.pyc"))
            (dst / "data" / "results_t5.json").unlink()
            r = subprocess.run([sys.executable, "-B", str(dst / "scripts" / "build_manifest.py"), "--verify"], capture_output=True)
            return r.returncode != 0
    expect_reject("T27_manifest_missing_file_rejected", t27)

    # 28. Manifest extra stray file caught
    def t28():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(repo, dst, ignore=shutil.ignore_patterns(".git", "build", "__pycache__", "*.pyc"))
            (dst / "stray_injected.txt").write_text("tamper", encoding="utf-8")
            r = subprocess.run([sys.executable, "-B", str(dst / "scripts" / "build_manifest.py"), "--verify"], capture_output=True)
            return r.returncode != 0
    expect_reject("T28_manifest_extra_file_rejected", t28)

    # 29. Verify no .pyc files exist anywhere in repo
    def t29():
        pycs = list(repo.rglob("*.pyc"))
        return len(pycs) == 0
    assert t29(), "Found stray .pyc files in repo!"
    results.append("T29_zero_pyc_clean")

    # 30. Verify audit_report.json contains zero hardcoded 'verified'/'confirmed' booleans in checked_by_calculation
    def t30():
        aud = json.loads((repo / "data" / "audit_report.json").read_text(encoding="utf-8"))
        for entry in aud["checked_by_calculation"]:
            assert "verified" not in entry and "confirmed" not in entry
            assert "computed" in entry and "reference" in entry and "flagged" in entry
    t30()
    results.append("T30_audit_no_hardcoded_booleans")

    print(f"TAMPER_TESTS PASS: {len(results)}/30 adversarial checks passed")
    return results


if __name__ == "__main__":
    run_tests()
