# PC-2168: Exact Conservation of Charge Currents in the Haldane–Shastry Chain

Solution repository for OpenRSI Physics Commons problem [`PC-2168` (`PC-002168`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-002168/), *Exact conservation of charge currents in the Haldane–Shastry chain*.

## Relation to Prior Work

- **Spin current ($n = 0$):** Settled via the Yangian generator $\Lambda^z$ in Bulchandani & Ha, *Phys. Rev. B* **110**, 195439 (`arXiv:2407.08727v2`, Sec. II.A, Eqs. (2)–(5), p. 3).
- **Energy current ($n = 2$):** Accepted partial community submission **#6655** (`fykuang02`, 2026-12-24) constructing the symmetric cut energy current with total sum $J_E = \frac{3J^2}{8} H_3$.
- **What is new here:** Addressing the remaining open charges ($n \ge 3$), the density-split (gauge) dependence, and uniform dominated convergence on the ring (as noted in the `#6655` review note), we prove and certify five theorems combining exact Dunkl algebra, `SymPy 1.14.0`, 80-dps `python-flint 0.9.0` Arb intervals, exact finite-ring diagonalization, an independent zero-warning ISO C++17 cross-check, and a dynamic primary-source literature audit (including 2025–2026 arXiv preprints).

## Headline Results

Using the Heisenberg continuity convention $\partial_t q_{n,x} = +i[H_2, q_{n,x}] = j_{n,x} - j_{n,x+1}$ so $J_{\mathrm{sym}}(H_n) := +i[H_2, X_{\mathrm{sym}}(H_n)]$ (corresponding to $-v(p)e_n(p)$ in the 1-magnon basis), and $K_{\mathrm{sym}}(C_n) := [H_2, X_{\mathrm{sym}}(C_n)]$ in the basis $C_2 = H_2$, $C_3 = -iH_3$, $C_4 = H_4^{\mathrm{pure}}$, $C_5^{\mathrm{pure}} = -iH_5^{\mathrm{pure}}$:

| Theorem | Core Result | Script & Output |
| :--- | :--- | :--- |
| **T1** | Exact principal-symbol theorem for rational Dunkl power sums: $\sum_j (p_j + \hat{\gamma}_j)^n = \operatorname{Tr}((\operatorname{diag}(p)+\Theta)^n)\cdot\mathbf{1}$ for all $N \ge 1, n \ge 0$, resolving Talstra & Haldane (1995) p. 12's mixed permutation–derivative remark on the rational line (`max_mixed_Kd = 8.33e-16` at $N=6, n=6$; 80-dps Arb non-id $\le 1.94\times 10^{-78}$). | `scripts/prove_theorem_1.py`, `data/results_t1.json` |
| **T2** | Exact finite-$N$ Dunkl–Jacobi boost $[\hat{I}_2, \hat{Y}_n] = 2(n+1)\hbar\hat{I}_{n+1}$, smash-to-spin order reversal $\Pi([A,B]_{\mathrm{smash}}) = -[\Pi(A),\Pi(B)]_{\mathrm{spin}}$, all-$n$ leading $(n+1)$-cycle Abel theorem ($-\frac{n+1}{2n}$), and exact term-by-term $\mathbb{Z}$ identities: $J_{\mathrm{sym}}(H_2) = +\frac{3}{8}H_3$ (credits `#6655`), $J_{\mathrm{sym}}(H_3) = +\frac{2}{3}H_4^{\mathrm{pure}} + \frac{2\pi^2}{9}H_2$, and $J_{\mathrm{sym}}(H_4^{\mathrm{pure}}) = -\frac{5}{8}H_5^{\mathrm{pure}} + \frac{\pi^2}{8}H_3$. Translation covariance verified to $< 1.8\times 10^{-77}$ (80-dps Arb). | `scripts/prove_theorem_2.py`, `data/results_t2.json` |
| **T3** | Continuity norm-convergence atlas: spin $j_{1,0}^S$ diverges in op-norm but has $\mathrm{HS}^2 = \zeta(3)/8 = 0.150257$ ($D_S(\infty) = \pi^2/48 = 0.205617$); energy $j_{2,0}$ ($\|j_{2,0}\|_{\mathrm{op}} \le \frac{3\sqrt{3}}{4}\zeta(3) = 1.561518$ SU(2), $1.803085$ univ.) and $q_{3,0}$ ($\le 4.164047$ SU(2), $4.808228$ univ.) converge in op-norm; $j_{3,0}^{(4)}$ and $j_{3,0}^{(2)}$ decay as $O((\ln r)^2/r^2)$ and $O((\ln r)/r^2)$ (and $O(r^{-3})$ in $L^2$). Gauge uniqueness: $H_2$ forces $w = \frac{1}{2}$ ($L=5..7$), $H_3$ forces $(\frac{1}{3},\frac{1}{3},\frac{1}{3})$ ($L=6$ Gram $\lambda_{\min} = 0.186252$), and $H_4$ $(0\,1)(2\,3),(0\,2)(1\,3)$ both vanish iff $w_1 = w_3$ (slot $0$ anchored). | `scripts/prove_theorem_3.py`, `data/results_t3.json` |
| **T4** | Exact finite-ring $[H_j^{\mathrm{ring}}, H_k^{\mathrm{ring}}] = 0$ and $[H_k^{\mathrm{ring}}, \Lambda^z] = 0$ on $L=4..7$ full Hilbert spaces ($\le 1.68\times 10^{-16}$) and $L=8$ $S^z$ sectors ($\le 6.46\times 10^{-17}$); uniform dominated-convergence envelopes ($c_3 = 0.413497$, $c_4 = 0.300105$, $H_3$ sum $34.0047$, $6\zeta(4) = 6.493939$); exact 1-magnon identities ($L=10..22$, err $\le 5.95\times 10^{-14}$). | `scripts/prove_theorem_4.py`, `data/results_t4.json` |
| **T5** | Nearest-neighbor XXX contrast ($L=6,7,8$, $n_\downarrow=3$): $J_3 = Q_4 + 2H - T_2$ fails $[H, J_3]=0$ (`rel_comm_J3 = 0.0427, 0.0257, 0.0153`) with diagonal residual `0.3230, 0.2722, 0.2327` outside $\operatorname{span}\{1,H,Q_4\}$ (and `0.2264` outside $\operatorname{span}\{1,H,Q_4,Q_6\}$ at $L=8$). $\mathrm{SU}(3)$ HS universality verified on $L=4$ ($\dim=81$, $\le 4.17\times 10^{-17}$) and $L=5$ ($\dim=243$, $\le 3.83\times 10^{-17}$). Yangian $\Lambda^z$ density converges in $\mathrm{HS}^2$ ($\pi^2/24 = 0.411234$), not op-norm. | `scripts/prove_theorem_5.py`, `data/results_t5.json` |

## Independent ISO C++17 Cross-Check

Zero-dependency `src/crosscheck_hs.cpp` compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (`data/cpp_crosscheck.json`):
- `t1_symbol_max_rel = 5.042e-16`
- `t2_abel_flux_j3_2cyc_max_err = 1.163e-13`
- `t3_j30_4cyc_continuity_max_err = 6.939e-18`
- `t4_ring_L4_L6_max_rel_comm = 1.688e-16`
- `t4_1magnon_L20_max_err = 7.638e-14`
- `t5_su3_L4_max_rel_comm = 4.603e-17`
- `t5_xxx_L7_j3_rel_comm = 2.566e-02` (`q3 = 0`, `q4 = 0`)

## Honest Scope Limitations

- Controlling the uniform exchange of the symmetric-window limit $M \to \infty$ with operator multiplication in $[\hat{I}_{2,M}^{(0)}, \hat{Y}_{n,M}^{(2,1)}]$ and proving explicit cut-current norm bounds for general $n \ge 5$ are **not** completed here; we state them explicitly as open technical steps.
- We do not redistribute any arXiv PDFs, `.tex` sources, or official catalogue files. When local extracted texts are absent, `scripts/audit_literature.py` still executes all 8 dynamic calculation checks (`3` programmatically flagged: `AUD-02`, `AUD-04`, `AUD-08`).

## Verification

Run the complete deterministic pipeline, C++17 cross-check, dynamic audit, SHA-256 manifest verification, 30-test adversarial tamper suite, optimization-flag refusal (`-O` / `PYTHONOPTIMIZE=1` exit `2`), and hygiene checks (`PYC_COUNT=0`, `LEAK_HITS=0`):

```bash
./verify.sh
```

See `proof.md` for full derivations, `log.md` for the chronological build/debug history, and `trace/events.jsonl` for the redacted `pc-trace/1` provenance record.

## License

Code is licensed under **Apache-2.0**; proof text, documentation, and generated data are licensed under **CC BY 4.0**. See `LICENSE`.
