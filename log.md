# Chronological Work & Bug-Catch Log (`PC-2168`)

All discoveries, failed explorations, numerical/sign bugs caught during verification, and fixes are logged honestly below.

1. **Problem discovery & URL fix:** Short URL `.../p/PC-2168/` returned HTTP 404; resolved to zero-padded `.../p/PC-002168/`. Checked GitHub issues for duplicates (`PC-2168`, `PC-002168`, `2407.08727`, `6655`, `Haldane-Shastry`). Found accepted partial submission `#6655` (`fykuang02`, 2026-12-24) for the energy current $J_E = \frac{3J^2}{8}H_3$; confirmed higher charges ($n \ge 3$), gauge uniqueness, and dominated convergence remained open.
2. **Primary-literature retrieval & citation fixes:**
   - `pdftotext` absent in environment; switched to Ghostscript `/usr/bin/gs -sDEVICE=txtwrite` with NUL-byte stripping, plus PNG rendering of key pages (`th94_p9.png`, `th94_p12.png`, `bh24_p3.png`, `bh24_p13.png`).
   - Visual inspection of `th94_p9.png` confirmed Eq. (27) contains the superscript `2` on $(z_i z_j / (z_{ij} z_{ji}))^2$, which text extraction drops onto line 434 above Eq. (27). Logged as `AUD-04`.
   - `arXiv:1911.11634` (404) replaced by correct Pozsgay preprints `arXiv:1910.12833v2` and `arXiv:2005.06242v1`.
   - Wrong Crossref DOI `10.1007/BF01025995` (Margolina 1990) replaced by verified `10.1007/BF01334745` (Inozemtsev 1990); removed 404 SciPost DOI `10.21468/SciPostPhys.8.1.016` and cited via `arXiv:1910.12833v2`.
   - Checked 2025–2026 arXiv preprints (`2503.15756v3`, `2507.13104v3`, `2602.15933v2`, `2606.20168v3`) confirming novelty for $J(H_n)$, $n \ge 3$.
3. **Abandoned exploratory ansatz (`Tr(M^{k-1} M_s)`):** Worked for $k=2,3$ and accidentally on $L=5$, but failed on $L=6,7$ (`rel ||[I_2, I_4]|| = 8e-4`, wrong $S_4$ coeff `+2` vs `-4` and $S_{5,3}$ coeff `+1` vs `+5/3`). Replaced by the exact rational Dunkl power-sum theorem (Theorem 1).
4. **Exploratory `eval_In0` bug:** Omitting $K$ action on coordinates produced spurious non-scalar terms; fixed by tracking accumulated permutation `p` acting on `(x, p)`.
5. **Theorem 1 script catches (Slurm `64140047`, `64140059`/`64140106`, `64140250`/`64140403`):**
   - `64140047` cancelled before run to fix `ratio_I5_5cyc == -5` (`r2=+2, r3=-3, r4=+4, r5=-5`).
   - `64140059` (`nid006957`, RC=1): SymPy caught reversed sign in $[\pi_j, x_m]$; fixed to $-\delta_{jm}\sum_{k\neq j} K_{jk} + (1-\delta_{jm})K_{jm}$ in `prove_theorem_1.py` and `proof.md`.
   - `64140250` (`nid004180`, RC=1): `arb_mat_pow` typo `aik = mat[i][k]` fixed to `aik = res[i][k]`.
   - Result: `T1 PASS` on `64140470` (`nid004289`) and all subsequent runs.
6. **Theorem 2 smash-to-spin reversal & Heisenberg sign unification (`64140470`/`64140662`, `64140759`/`64140872`):**
   - `64140470` (`nid004289`, RC=1): duplicate `ratio_I5_5cyc == 5` assertion at line 539 updated to `-5`; fixed `da_I20_a1` asymptotic sign `+8a/M^3` (not `-8a/M^3`); cancelled pending `64140754` and expanded `f3_val` window to `M=160` (`err = 0.199 < 0.25`).
   - `64140759` (`nid006376`, RC=1): stopped at `J3_rec` assertion (line 697). Exact `Fraction` check on $L=4$ proved the smash-to-spin order-reversal identity $\Pi([A, B]_{\mathrm{smash}}) = -[\Pi(A), \Pi(B)]_{\mathrm{spin}}$ for $S_N$-equivariant pure-permutation $A, B$ (with `cs / (2(n+1)I_{n+1}) = +1` and `cf / (2(n+1)I_{n+1}) = -1` for both $n=2,3$, and earlier explicit $L=4$ split `4.5 + 23.0 + 0.5 == 28.0 == 2*I_4[t12]`), and pinned the single sign slip on the $2 a_3 \hat{I}_2^{(1)}$ term in `K3_rec`.
   - Exact 1-magnon check of $e_5(p)$ at $L=14$ (`-v*e4 = -0.625*e5 + 1.2526*e3`, residual `1.05e-13`, vs `-5/8` and `pi^2/8 = 1.2337`) unified the Heisenberg current convention $J_{\mathrm{sym}}(H_n) := +i[H_2, X_{\mathrm{sym}}(H_n)] \leftrightarrow -v(p)e_n(p)$, giving $J_{\mathrm{sym}}(H_3) = +\frac{2}{3}H_4^{\mathrm{pure}} + \frac{2\pi^2}{9}H_2$ (with $K_{\mathrm{sym}}(C_3) = [H_2, X_{\mathrm{sym}}(C_3)] = -\frac{2}{3}H_4^{\mathrm{pure}} - \frac{2\pi^2}{9}H_2$).
7. **Theorem 3 catches (`64141106`/`64141545`, `nid004492`, RC=1 + preflight):**
   - `T1 PASS`, `T2 PASS`. `prove_theorem_3.py` line 113 failed `abs(hs2_u - 0.75) < 1e-13` because the 3-qubit eigenvalues of $iU_{012}$ are $\{0^{\times 6}, +\sqrt{3}^{\times 2}, -\sqrt{3}^{\times 2}\}$, giving normalized $\mathrm{HS}^2 = 12/8 = 1.5$.
   - `j3_2_shells` truncation at `a in [-r-300, 300]` left $O(a^{-3})$ tail $\approx 8.8\times 10^{-10}$; expanded to `[-r-800, 800]`, `c` up to `max(r+1200, 3000)`, tolerance `1e-6 * |exact| + 1e-9` (actual max rel err `1.11e-6` at `r=80`).
   - Exact SymPy evaluation of `(0 2)(1 3)` with `perm[0] = 0` anchored showed both `(0 1)(2 3)` and `(0 2)(1 3)` vanish iff `w_1 = w_3` (opposite-slot equality), not `w_0 = w_2`; updated `prove_theorem_3.py` and `proof.md`.
8. **Theorem 4 catches (`64141656`/`64141891`, `nid004272`, RC=1 + preflight):**
   - `H4` monotone sum `sum_{x,y,z>=1, x+y+z<=79} 1/(xyz(x+y+z)) = 5.182064` is `79.8%` of $6\zeta(4) = 6.493939$ (slow $O((\ln r)^2/r)$ tail); adjusted assertion to `> 0.75 * dom` and added an $O(r^2)$ harmonic check to `r <= 500` (`> 0.94 * dom`).
   - `64141656`: `T1`, `T2`, `T3` PASS; `check_1magnon_hydrodynamics()` hit `TypeError` calling `math.sin` on NumPy array `ds`; changed to `np.sin`.
9. **Theorem 5 catches (`64141966`/`64142152`, `nid004189`, RC=1 + preflight):**
   - Preflight spotted `q_list = [np.zeros((m, m), ...)]` shape typo (fixed to `np.zeros(m, ...)`) and tightened Cauchy circle radius from `0.20` to `0.10` (`q2_check = 8.30e-16` on $L=6$).
   - `64141966`: `T1–T4` PASS; XXX `rel_comm_J3` is `0.0427` ($L=6$), `0.0257` ($L=7$), `0.0153` ($L=8$) (because `||[H,J3]||_F / sqrt(L*m) ~ 2.0`, while `||H||_F ||J3||_F` grows faster), below the arbitrary `0.05`/`0.1` thresholds in `prove_theorem_5.py`, `audit_literature.py`, and `crosscheck_hs.cpp`. Updated all three thresholds to `0.01` (`> 10^{13}` above machine zero `0.000`).
10. **First full green compute-node run (`64142268`/`64142373`, `nid004157`, RC=0):**
    - `T1–T5`, ISO C++17 `-Werror` cross-check, dynamic primary-source audit (`8` calculated / `3` flagged / `20` manual / `10/10` local PDF anchors), `manifest.json` (`19` files), `30/30` tamper tests, `OPT_GUARD=PASS`, `PYC_COUNT=0`, `LEAK_HITS=0`, `VERIFY_ALL=PASS`.
11. **Hygiene fix:** Escaped self-matching regex literals in `verify.sh` (`[s]k-`, etc.) so `verify.sh` does not match itself.
