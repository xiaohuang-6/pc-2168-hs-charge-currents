# Exact Conservation of Higher Charge Currents in the Haldane–Shastry Chain

**Problem:** [PC-2168 · Exact conservation of charge currents in the Haldane–Shastry chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-002168/)  
**Status:** Substantial partial-to-structural result building on settled spin-current conservation (`arXiv:2407.08727v2`, Sec. II.A) and accepted community submission [`#6655`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6655) (symmetric energy current $J_E = \frac{3J^2}{8} H_3$).

---

## 0. Conventions and Normalization

Let $P_{ab}$ exchange the spins at sites $a$ and $b$ on a spin chain (arbitrary $\mathrm{SU}(p)$, $p \ge 2$; for $p = 2$, $P_{ab} = 2\,\mathbf{S}_a \cdot \mathbf{S}_b + \frac{1}{2}\mathbf{1}$). Dropping scalar constants and setting $J = 1$, $\hbar = 1$, and lattice spacing $1$, define the chord distance function
$$
s_L(u) := \frac{L}{\pi}\sin\!\left(\frac{\pi u}{L}\right) \quad (\text{ring of length } L), \qquad s_\infty(u) := u \quad (\text{infinite line } \mathbb{Z}).
$$
The Haldane–Shastry Hamiltonian is
$$
H_2 = \sum_{a<b} \frac{P_{ab}}{2\,s(a-b)^2}.
$$
Permutations act rightmost first: $(pq)(i) = p(q(i))$. For distinct sites $(i_1,\dots,i_k)$, write $(i_1 i_2 \cdots i_k)$ for the $k$-cycle $i_1 \mapsto i_2 \mapsto \cdots \mapsto i_k \mapsto i_1$, and define the single-cycle interaction sums (each directed $k$-cycle counted once):
$$
C_k := \sum_{\substack{i_1,\dots,i_k\text{ distinct}\\ \text{modulo cyclic shift}}} \frac{P_{i_1 i_2 \cdots i_k}}{s(i_1-i_2)\,s(i_2-i_3)\cdots s(i_k-i_1)}.
$$
In particular, $C_2 = -2 H_2$ (since $s(a-b)s(b-a) = -s(a-b)^2$), and $i C_3 = i \sum_{a<b<c} \frac{P_{abc}-P_{acb}}{s(b-a)s(c-b)s(c-a)}$ is Hermitian. Throughout, the pure-permutation higher charges in the standard normalization are:
$$
\begin{aligned}
H_2 &= -\tfrac{1}{2} C_2 = \sum_{a<b} \frac{P_{ab}}{2\,s(a-b)^2}, \\
H_3 &= i C_3 = \sum_{a<b<c} \frac{i\,(P_{abc}-P_{acb})}{s(b-a)s(c-b)s(c-a)}, \\
H_4^{\mathrm{pure}} &= C_4 - \sum_{a<b} \frac{P_{ab}}{s(a-b)^4}, \\
H_5^{\mathrm{pure}} &= i C_5 + i \sum_{\substack{a,b,c\text{ distinct}\\ \text{mod cyclic}}} \frac{s(a-b)^{-2}+s(b-c)^{-2}+s(c-a)^{-2}}{s(a-b)s(b-c)s(c-a)}\,P_{abc}.
\end{aligned}
$$
Note on printed literature (`arXiv:cond-mat/9411065v1`, Eq. (27), p. 9): the two-body term of $H_4$ is $-2\sum'_{i,j}\left(\frac{z_i z_j}{z_{ij} z_{ji}}\right)^2 (P_{ij}-1)$, where raw PDF text extraction separates the superscript $2$ onto the line above; visual inspection of the rendered page-9 PNG confirms the exponent $2$, and $z_i z_j / (z_{ij} z_{ji}) = (4\sin^2[\pi(i-j)/L])^{-1}$ gives the $s(a-b)^{-4}$ term above.

For any charge density $q_{n,s}$ satisfying the discrete continuity equation $\dot{q}_{n,s} = i[H_2, q_{n,s}] = j_{n,s} - j_{n,s+1}$ on $\mathbb{Z}$, multiplying by $s$ and summing formally yields the dipole-moment boost formula
$$
J_n = \sum_{s\in\mathbb{Z}} j_{n,s} = i\big[H_2, X_n\big], \qquad X_n := \sum_{s\in\mathbb{Z}} s\,q_{n,s}.
$$
In our proofs on $\mathbb{Z}$, we work with the Hermitian-vs-skew convention $[H_2, X_n]$ (tracking every factor of $i$ explicitly: $i[H_2, X_{\mathrm{sym}}(i C_3)] = -[H_2, X_{\mathrm{sym}}(C_3)]$, so $J_{\mathrm{sym}}(H_3) = -[H_2, X_{\mathrm{sym}}(C_3)]$ corresponds to $H_4^{\mathrm{pure}}$ and $H_2$ with real coefficients).

---

## 1. Theorem 1 — Exact Principal-Symbol Theorem for Rational Dunkl Power Sums

Consider the smash product $\mathcal{A}_N := \mathbb{C}(x_1,\dots,x_N)[p_1,\dots,p_N] \rtimes \mathbb{C}[S_N]$ on distinct coordinates $x_1,\dots,x_N$, with multiplication rules $K_{ab} x_c = x_{K_{ab}(c)} K_{ab}$ and $K_{ab} p_c = p_{K_{ab}(c)} K_{ab}$. Define
$$
\hat{\gamma}_j := \sum_{k\neq j} \frac{1}{x_j - x_k} K_{jk}, \qquad \pi_j := p_j + \hat{\gamma}_j, \qquad \Theta_{ab}(x) := \frac{1-\delta_{ab}}{x_a - x_b}, \qquad L(x,p) := \operatorname{diag}(p) + \Theta(x).
$$

**Theorem 1.** *For all $N \ge 1$ and all integers $n \ge 0$,*
$$
\sum_{j=1}^N \pi_j^n = \operatorname{Tr}\!\big(L(x,p)^n\big)\cdot\mathbf{1} \quad \text{in } \mathcal{A}_N.
$$

**Proof.**
1. *Degenerate affine Hecke relations.* Direct computation gives:
   - $[\pi_j, x_m] = \sum_{k\neq j} \frac{1}{x_j-x_k}[K_{jk}, x_m] = -\delta_{jm}\sum_{k\neq j} K_{jk} + (1-\delta_{jm})K_{jm}$.
   - $K_{mk}\pi_m = \pi_k K_{mk}$ (and $[K_{mk}, \pi_j] = 0$ for $j \notin \{m,k\}$).
   - $[\pi_i, \pi_j] = [p_i, \hat{\gamma}_j] + [\hat{\gamma}_i, p_j] + [\hat{\gamma}_i, \hat{\gamma}_j] = 0$, because $[p_i, \hat{\gamma}_j] = \frac{p_i - p_j}{x_j - x_i}K_{ij} = -[\hat{\gamma}_i, p_j]$ and $[\hat{\gamma}_i, \hat{\gamma}_j] = 0$ by the rational Arnold/Fay identity $\frac{1}{x_{ij}x_{jk}} + \frac{1}{x_{jk}x_{ki}} + \frac{1}{x_{ki}x_{ij}} = 0$.
2. *Commutation with all coordinates.* For any $m \in \{1,\dots,N\}$ and $n \ge 1$,
   $$
   \left[\sum_{j=1}^N \pi_j^n,\; x_m\right] = -\sum_{k\neq m} \sum_{r=0}^{n-1} \big(\pi_m^r K_{mk} \pi_m^{n-1-r} - \pi_k^r K_{mk} \pi_k^{n-1-r}\big) = -\sum_{k\neq m} \sum_{r=0}^{n-1} \big(\pi_m^r \pi_k^{n-1-r} - \pi_k^r \pi_m^{n-1-r}\big) K_{mk} = 0,
   $$
   where we used $K_{mk}\pi_m = \pi_k K_{mk}$, $K_{mk}\pi_k = \pi_m K_{mk}$, $[\pi_m,\pi_k] = 0$, and reindexed $r \mapsto n-1-r$ in the second sum.
3. *Scalar reduction.* Write $\sum_{j=1}^N \pi_j^n = \sum_{\sigma\in S_N} f_\sigma(x,p)\,\sigma$. Commuting with $x_m$ yields $f_\sigma(x,p)(x_{\sigma(m)} - x_m) = 0$ for all $m$. Since the coordinates $x_i$ are distinct, $f_\sigma(x,p) \equiv 0$ for every $\sigma \neq \mathrm{id}$, so $\sum_{j=1}^N \pi_j^n = f_{\mathrm{id}}(x,p)\cdot\mathbf{1}$.
4. *Evaluation via the linear map $\varepsilon$.* Define the $\mathbb{C}(x)[p]$-linear map $\varepsilon(\sum_\sigma g_\sigma\,\sigma) := \sum_\sigma g_\sigma$. For fixed $j$ and any $A = \sum_\sigma g_\sigma\,\sigma$, set $v_r(a) := \sum_{\sigma:\sigma(j)=a} g_\sigma$. Right multiplication by $\pi_j$ yields
   $$
   A\,\pi_j = \sum_\sigma g_\sigma p_{\sigma(j)}\,\sigma + \sum_\sigma \sum_{k\neq j} \frac{g_\sigma}{x_{\sigma(j)} - x_{\sigma(k)}}\,(\sigma K_{jk}).
   $$
   Setting $\tau = \sigma K_{jk}$ gives $\tau(j) = \sigma(k) = b$ and $\sigma(j) = a \neq b$, so $v_{r+1}(b) = p_b v_r(b) + \sum_{a\neq b} \frac{v_r(a)}{x_a - x_b} = (L^\top v_r)_b$ with $v_0 = \mathbf{e}_j$. Thus $\varepsilon(\pi_j^n) = \mathbf{1}^\top (L^\top)^n \mathbf{e}_j = \mathbf{e}_j^\top L^n \mathbf{1}$, and hence $f_{\mathrm{id}} = \varepsilon(\sum_j \pi_j^n) = \mathbf{1}^\top L^n \mathbf{1}$.
5. *Polychronakos trace identity.* With $X = \operatorname{diag}(x_1,\dots,x_N)$, we have $([X,L])_{ab} = (x_a - x_b)\frac{1-\delta_{ab}}{x_a-x_b} = 1 - \delta_{ab}$, so $\mathbf{1}\mathbf{1}^\top = I + [X,L]$. By cyclicity of the trace,
   $$
   \mathbf{1}^\top L^n \mathbf{1} = \operatorname{Tr}\!\big(L^n(I + [X,L])\big) = \operatorname{Tr}(L^n) + \underbrace{\operatorname{Tr}(L^{n+1}X - L^n X L)}_{=\,0} = \operatorname{Tr}(L^n). \qquad \square
   $$

### Corollaries (Differential Dunkl Expansion)

Let $\hat{d}_j := \hbar\partial_{x_j} + \hat{\gamma}_j$ and $\hat{I}_n(\hbar) := \sum_{j=1}^N \hat{d}_j^n = \sum_{r=0}^n \hbar^r \sum_{s=0}^r \hat{I}_n^{(r,s)}$, normal-ordered with all $\partial$'s to the left of $S_N$, where $\hat{I}_n^{(r,s)}$ is homogeneous of degree $s$ in $\partial$. Since $[\hbar\partial_a, f(x)] = \hbar(\partial_a f)(x)$ increases the power of $\hbar$ by $1$ while lowering the $\partial$-degree by $1$, the maximal-derivative diagonal $s = r$ receives no derivative commutators and is obtained directly by substituting $p_a \mapsto \partial_a$ in the homogeneous degree-$r$ part of Theorem 1:

- **Corollary 1a ($r = s = 0$):** $\hat{I}_n^{(0)} = \operatorname{Tr}(\Theta^n)\cdot\mathbf{1}$ is purely scalar for all $N, n$.
- **Corollary 1b ($r = s = 1$):** $\hat{I}_n^{(1,1)} = n\sum_{m=1}^N (\Theta^{n-1})_{mm}\,\partial_{x_m}\cdot\mathbf{1}$ is purely scalar. **All mixed permutation–derivative terms vanish identically for every $N \ge 1$ and $n \ge 0$**, providing an exact algebraic explanation on the rational line for the phenomenon noted by Talstra & Haldane (`cond-mat/9411065v1`, p. 12).
- **Corollary 1c ($r = s = k$):** Every $\hat{I}_n^{(k,k)}$ is purely scalar. Consequently, for $E := \frac{1}{2}\sum_{m=1}^N x_m^2$ and $\hat{Y}_n := \frac{1}{\hbar}[\hat{I}_{n+1}, E]$, the maximal-derivative component $\hat{Y}_n^{(k,k)} = \frac{1}{\hbar}[\hat{I}_{n+1}^{(k+1,k+1)}, E]$ is purely scalar for all $k \ge 0$. In particular,
  $$
  \hat{Y}_n^{(0)} = (n+1)\operatorname{Tr}(X\Theta^n)\cdot\mathbf{1}, \qquad \hat{Y}_n^{(1,1)} = (n+1)\sum_{a=1}^N \sum_{r=0}^{n-1} (\Theta^r X \Theta^{n-1-r})_{aa}\,\partial_{x_a}\cdot\mathbf{1}.
  $$
- **Corollary 1d (Bulk $\mathbb{Z}$ Fourier coefficients):** On $\mathbb{Z}$, $\Theta_{ab} = (1-\delta_{ab})/(a-b)$ has Fourier symbol $\hat{\theta}(k) = -i\operatorname{sgn}(k)(\pi - |k|)$ for $k \in [-\pi, \pi)$. Hence
  $$
  a_n := n(\Theta^{n-1})_{00} = \frac{n}{2\pi}\int_{-\pi}^\pi \big(-i\operatorname{sgn}(k)(\pi - |k|)\big)^{n-1}\,dk = \begin{cases} (-1)^{(n-1)/2}\pi^{n-1}, & n\text{ odd}, \\ 0, & n\text{ even}. \end{cases}
  $$
  Moreover, writing $x_b = x_a + (b - a)$ splits $\sum_{r=0}^{n-1}(\Theta^r X \Theta^{n-1-r})_{aa} = a_n x_a + b_n$, where $b_n = 0$ identically on every symmetric window $\{-M,\dots,M\}$ at $a = 0$: for even $n$, $\Theta^\top = -\Theta$ pairs $r$ with $n-1-r$ with sign $(-1)^{n-1} = -1$; for odd $n$, reflection $S_{ij} = \delta_{i,-j}$ sends $\Theta \mapsto -\Theta$ and $X \mapsto -X$, giving sign $(-1)^n = -1$.

Certified by `scripts/prove_theorem_1.py` (SymPy exact + 80-dps `python-flint` Arb; see `data/results_t1.json`).

---

## 2. Theorem 2 — Exact Dunkl–Jacobi Boost Identity and Higher Charge Currents

### 2.1 Exact Finite-$N$ Dunkl–Jacobi Identity (All $N \ge 1, n \ge 0$)

Let $E := \frac{1}{2}\sum_{m=1}^N x_m^2$ and $\hat{Y}_n := \frac{1}{\hbar}[\hat{I}_{n+1}, E]$.

**Theorem 2a.** *For all $N \ge 1$, all integers $n \ge 0$, and all $\hbar$,*
$$
\hat{Y}_n = \sum_{j=1}^N \sum_{r=0}^n \hat{d}_j^r x_j \hat{d}_j^{n-r}, \qquad \big[\hat{I}_2, \hat{Y}_n\big] = 2(n+1)\hbar\,\hat{I}_{n+1}.
$$

**Proof.** Using $[\hat{d}_j, x_m] = \hbar\delta_{jm} - \delta_{jm}\sum_{k\neq j} K_{jk} + (1-\delta_{jm})K_{jm}$ and $K_{jk}x_j = x_k K_{jk}$,
$$
[\hat{d}_j, E] = \tfrac{1}{2}\sum_{m=1}^N \{x_m, [\hat{d}_j, x_m]\} = \hbar x_j + \tfrac{1}{2}\sum_{k\neq j}\big(\{x_k, K_{jk}\} - \{x_j, K_{jk}\}\big) = \hbar x_j.
$$
Hence $\hat{Y}_n = \frac{1}{\hbar}[\hat{I}_{n+1}, E] = \sum_j \sum_{r=0}^n \hat{d}_j^r x_j \hat{d}_j^{n-r}$. For $n = 1$, $\frac{1}{2}\sum_{j\neq k} \frac{x_j+x_k}{x_j-x_k} K_{jk} = 0$ by antisymmetry, so $\hat{D}_{\mathrm{dil}} := \frac{1}{2}\hat{Y}_1 = \frac{\hbar}{2}\sum_j \{x_j, \partial_{x_j}\}$ is the ordinary Euler dilation operator with zero permutation terms. Because $\hat{d}_j$ is homogeneous of degree $-1$ under $x_j \mapsto \lambda x_j$, $[\hat{d}_j, \hat{D}_{\mathrm{dil}}] = \hbar\hat{d}_j$ and thus $[\hat{I}_{n+1}, \hat{D}_{\mathrm{dil}}] = (n+1)\hbar\,\hat{I}_{n+1}$. Since $[\hat{I}_2, \hat{I}_{n+1}] = 0$, the Jacobi identity yields
$$
\big[\hat{I}_2, \hat{Y}_n\big] = \frac{1}{\hbar}\big[\hat{I}_2, [\hat{I}_{n+1}, E]\big] = \frac{1}{\hbar}\big[\hat{I}_{n+1}, [\hat{I}_2, E]\big] = 2\big[\hat{I}_{n+1}, \hat{D}_{\mathrm{dil}}\big] = 2(n+1)\hbar\,\hat{I}_{n+1}. \qquad \square
$$

### 2.2 $O(\hbar^2)$ Pure-Permutation Projection and Translation Covariance

Expanding Theorem 2a to $O(\hbar^2)$ and extracting the derivative-free part gives:
$$
\big[\hat{I}_2^{(1)}, \hat{Y}_n^{(1,0)}\big] + \big[\hat{I}_2^{(1)}, \hat{Y}_n^{(1,1)}\big]_{\mathrm{perm}} + \big[\hat{I}_2^{(2)}, \hat{Y}_n^{(0)}\big]_{\mathrm{perm}} + \big[\hat{I}_2^{(0)}, \hat{Y}_n^{(2)}\big]_{\mathrm{perm}} = 2(n+1)\hat{I}_{n+1}^{(1,0)}.
$$
By Corollary 1c:
- $\hat{Y}_n^{(0)}$ is purely scalar, so $[\hat{I}_2^{(2)}, \hat{Y}_n^{(0)}]$ contains **no non-identity permutations**.
- $\hat{Y}_n^{(2,2)}$ is purely scalar, so the $\partial_a\partial_b\hat{I}_2^{(0)}$ contribution to $[\hat{I}_2^{(0)}, \hat{Y}_n^{(2)}]_{\mathrm{perm}}$ is **purely scalar**. The only possible non-scalar term in $[\hat{I}_2^{(0)}, \hat{Y}_n^{(2)}]_{\mathrm{perm}}$ is proportional to $\partial_a \hat{I}_2^{(0)} = 4\sum_{k\neq a}(x_a - x_k)^{-3}$, which vanishes as $+8a/M^3 + O(M^{-4}) \to 0$ for fixed $a \in \mathbb{Z}$ on the symmetric window $\{-M,\dots,M\}$ (and is explicitly checked to vanish identically in bulk for $L=5$, $n=2..5$ and $L=6$, $n=3,4$).
- $\hat{Y}_n^{(1,1)}$ satisfies $\frac{f_{n,M}(a)-f_{n,M}(b)}{a-b} \to (n+1)a_n$, so (since $[\sum_p f_p K_p, \sum_a h_a \partial_a]_{\mathrm{perm}} = -\sum_{p,a} h_a (\partial_a f_p) K_p$ and $f_{ij} \propto (x_i - x_j)^{-2}$ is homogeneous of degree $-2$) $[\hat{I}_2^{(1)}, \hat{Y}_n^{(1,1)}]_{\mathrm{perm}} \to +2(n+1)a_n \hat{I}_2^{(1)}$ (with $a_{2m}=0$, $a_{2m+1}=(-1)^m\pi^{2m}$).
- **Smash-to-spin order reversal:** In the smash product, $K_p g_q(x) K_q = g_q(p\cdot x) K_{pq}$. For any $S_N$-equivariant pure-permutation operators $A = \sum_p f_p(x) K_p$ and $B = \sum_q g_q(x) K_q$, equivariance gives $g_q(p\cdot x) = g_{pqp^{-1}}(x)$; setting $q' = pqp^{-1}$ yields $pq = q'p$, hence
  $$
  AB = \sum_{p,q'} f_p(x) g_{q'}(x) K_{q'p}, \qquad \Pi\!\big([A, B]_{\mathrm{smash}}\big) = -\big[\Pi(A), \Pi(B)\big]_{\mathrm{spin}},
  $$
  where $\Pi(\sum_r c_r(x) K_r) := \sum_r c_r(x) P_r$ (verified directly in exact `Fraction` on $L = 4$ for $n = 2, 3$).
- **Translation covariance:** Shifting $x_j \mapsto x_j + c$ sends $E \mapsto E + c\sum_m x_m + \frac{1}{2}Nc^2$ and $[\hat{I}_{n+1}, \sum_m x_m] = (n+1)\hbar\,\hat{I}_n$, so
  $$
  \hat{Y}_n^{(1,0)}(x+c) = \hat{Y}_n^{(1,0)}(x) + c(n+1)\hat{I}_n^{(1,0)}(x).
  $$
  Thus $\frac{1}{n+1}\hat{Y}_n^{(1,0)}$ transforms as a genuine dipole moment of a translation-covariant density of $\hat{I}_n^{(1,0)}$, giving formally
  $$
  -\big[\hat{I}_2^{(1)},\; \tfrac{1}{n+1}\hat{Y}_n^{(1,0)}\big]_{\mathrm{spin}} + 2 a_n \hat{I}_2^{(1)} = 2\hat{I}_{n+1}^{(1,0)},
  $$
  so $\big[\hat{I}_2^{(1)}, \tfrac{1}{n+1}\hat{Y}_n^{(1,0)}\big]_{\mathrm{spin}} = -2\hat{I}_{n+1}^{(1,0)} + 2 a_n \hat{I}_2^{(1)} \in \operatorname{span}\{\hat{H}_2, \hat{H}_3, \dots, \hat{H}_{n+1}\}$.

*Honest scope remark:* Controlling the uniform exchange of the $M \to \infty$ limit with operator multiplication in $[\hat{I}_{2,M}^{(0)}, \hat{Y}_{n,M}^{(2,1)}]$ and establishing explicit cut-current norm bounds for general $n \ge 5$ are not proved here; we prove the exact finite-$N$ algebraic identity for all $n$, the exact translation covariance for all $n$, the exact leading-cycle Abel theorem for all $n \ge 2$, and the **exact, term-by-term closed-form infinite-$\mathbb{Z}$ identities for $n = 2, 3, 4$** below.

### 2.3 All-$n$ Leading $(n+1)$-Cycle Abel-Summation Theorem

**Theorem 2b.** *For every $n \ge 2$, with symmetric center-of-mass moment $X_{\mathrm{sym}}(C_n) := \sum_{\mathrm{dist\,cyc}} \frac{\bar{x}}{x_{12}\cdots x_{n1}} P_{i_1\cdots i_n}$ ($\bar{x} = \frac{1}{n}\sum_{r=1}^n x_{i_r}$), the coefficient of every directed $(n+1)$-cycle $(a_0,\dots,a_n)$ in $[H_2, X_{\mathrm{sym}}(C_n)]$ equals $-\frac{n+1}{2n}\prod_{k=0}^n (a_k - a_{k+1})^{-1}$.*

**Proof.** Isolating vertex $a_k$ as the site added by $H_2$ to the $n$-cycle $\hat{a}_k = (a_0,\dots,\widehat{a_k},\dots,a_n)$ and factoring out $\prod_{j=0}^n (a_j - a_{j+1})^{-1}$ gives, with $u_k = a_k - a_{k+1}$, $v_k = a_{k-1} - a_k$, and $S = \sum_{j=0}^n a_j$:
$$
\frac{1}{2}\left(\frac{1}{u_k^2} - \frac{1}{v_k^2}\right)\frac{u_k v_k}{u_k + v_k}\cdot\frac{S - a_k}{n} = \frac{1}{2}\left(\frac{1}{u_k} - \frac{1}{v_k}\right)\frac{S - a_k}{n}.
$$
The $S/n$ sum telescopes to $0$. Abel summation of the $-a_k/n$ part pairs $\frac{1}{u_k}$ with $a_{k+1} - a_k = -u_k$:
$$
\sum_{k=0}^n \frac{1}{2n}\cdot\frac{a_{k+1} - a_k}{a_k - a_{k+1}} = \sum_{k=0}^n \left(-\frac{1}{2n}\right) = -\frac{n+1}{2n}. \qquad \square
$$

### 2.4 Exact Term-by-Term Infinite-$\mathbb{Z}$ Current Identities ($n = 2, 3, 4$)

Use the Heisenberg continuity convention $\partial_t q_{n,x} = +i[H_2, q_{n,x}] = j_{n,x} - j_{n,x+1}$, giving the physical total current $J_{\mathrm{sym}}(H_n) := +i[H_2, X_{\mathrm{sym}}(H_n)]$ (corresponding to $-v(p)e_n(p)$ in the 1-magnon basis), and the group-algebra commutator $K_{\mathrm{sym}}(C_n) := [H_2, X_{\mathrm{sym}}(C_n)]$ in the basis $C_2 = H_2$, $C_3 = -i H_3$, $C_4 = H_4^{\mathrm{pure}}$, $C_5^{\mathrm{pure}} = -i H_5^{\mathrm{pure}}$ (so $J_{\mathrm{sym}}(H_2) = i K_{\mathrm{sym}}(C_2)$, $J_{\mathrm{sym}}(H_3) = -K_{\mathrm{sym}}(C_3)$, and $J_{\mathrm{sym}}(H_4^{\mathrm{pure}}) = i K_{\mathrm{sym}}(C_4)$). Matching with the Dunkl expansion $\hat{I}_2^{(1)} = -4 H_2$, $\hat{I}_3^{(1)} = -3 C_3 - \pi^2 P$, $\hat{I}_4^{(1)} = +4 H_4^{\mathrm{pure}} + \frac{16\pi^2}{3} H_2$, $\hat{I}_5^{(1)} = -5 C_5^{\mathrm{pure}} + 5\pi^2 C_3 + \pi^4 P$ (where $\pi^2$ arises from $g_a = \sum_{k\neq a}(a-k)^{-2} = \pi^2/3$), we prove term-by-term on $\mathbb{Z}$:

1. **$n = 2$ (energy current; crediting `#6655`):** $J_{\mathrm{sym}}(H_2) = +\frac{3}{8} H_3$ ($K_{\mathrm{sym}}(C_2) = +\frac{3}{8} C_3$).
   *Dunkl check:* $-(-4)(-4)K_{\mathrm{sym}}(C_2) = +2(-3C_3) \implies K_{\mathrm{sym}}(C_2) = +\frac{3}{8}C_3$.
2. **$n = 3$ (third-charge current, **new beyond `#6655`**):**
   $$
   J_{\mathrm{sym}}(H_3) = +\frac{2}{3} H_4^{\mathrm{pure}} + \frac{2\pi^2}{9} H_2 \qquad \Big(K_{\mathrm{sym}}(C_3) = -\frac{2}{3} H_4^{\mathrm{pure}} - \frac{2\pi^2}{9} H_2\Big).
   $$
   *4-cycles:* exact symbolic coefficient $-\frac{2}{3}\big[(a_0-a_1)(a_1-a_2)(a_2-a_3)(a_3-a_0)\big]^{-1}$ in $K_{\mathrm{sym}}(C_3)$ (Theorem 2b and direct SymPy).  
   *2-cycles:* for pair $(0, r)$ ($r \ge 1$) and third site $c \in \mathbb{Z}\setminus\{0,r\}$, the summand in $K_{\mathrm{sym}}(C_3)$ admits the exact partial-fraction decomposition
   $$
   \frac{1}{3r^3}\!\left(\frac{1}{c-r} - \frac{1}{c}\right) + \frac{1}{3r^2}\!\left(\frac{1}{(c-r)^2} - \frac{2}{c^2}\right) - \frac{2}{3r(c-r)^3} - \frac{1}{3rc^3}.
   $$
   The residue sum vanishes identically (absolute convergence), and exact summation over $c \in \mathbb{Z}\setminus\{0,r\}$ yields $+\frac{2}{3r^4} - \frac{\pi^2}{9r^2} = -\frac{2}{3}\!\left(-\frac{1}{r^4}\right) - \frac{2\pi^2}{9}\!\left(\frac{1}{2r^2}\right)$.  
   *Dunkl check:* $-(-4)(-3)K_{\mathrm{sym}}(C_3) + 2(-\pi^2)(-4H_2) = +2\!\left(4H_4^{\mathrm{pure}} + \frac{16\pi^2}{3}H_2\right) \implies -12 K_{\mathrm{sym}}(C_3) = 8H_4^{\mathrm{pure}} + \frac{8\pi^2}{3}H_2 \implies K_{\mathrm{sym}}(C_3) = -\frac{2}{3}H_4^{\mathrm{pure}} - \frac{2\pi^2}{9}H_2$.
3. **$n = 4$ (fourth-charge current, **new beyond `#6655`**):**
   $$
   J_{\mathrm{sym}}(H_4^{\mathrm{pure}}) = -\frac{5}{8} H_5^{\mathrm{pure}} + \frac{\pi^2}{8} H_3 \qquad \Big(K_{\mathrm{sym}}(C_4) = -\frac{5}{8} C_5^{\mathrm{pure}} + \frac{\pi^2}{8} C_3\Big).
   $$
   *5-cycles:* $-\frac{5}{8}$ (Theorem 2b and exact rational checks).  
   *Disjoint $(2,2)$-cycles:* $(0\,1)(2\,3)$ vanishes **identically** symbolically in SymPy for the symmetric weight $w_0 = w_1 = w_2 = w_3 = \frac{1}{4}$.  
   *3-cycles:* for each triple $(a,b,c)$, exact partial-fraction summation over $d \in \mathbb{Z}\setminus\{a,b,c\}$ (zero residue sum, absolute convergence) plus the 2-body contribution yields $-\frac{5}{8} t_{abc}(s_{ab}^{-2}+s_{bc}^{-2}+s_{ca}^{-2}) + \frac{\pi^2}{8} t_{abc}$.  
   *2-cycles:* vanish identically by spatial reflection $x \mapsto a + b - x$ (since $H_4^{\mathrm{pure}}$ is parity-even, $J_{\mathrm{sym}}(H_4^{\mathrm{pure}})$ is parity-odd, and $P_{ab}$ is parity-even).  
   *Dunkl check:* $-(-4)(+4)K_{\mathrm{sym}}(C_4) - (-4)\!\left(\frac{16\pi^2}{3}\right)\!\left(\frac{3}{8}C_3\right) = +2\!\left(-5 C_5^{\mathrm{pure}} + 5\pi^2 C_3\right) \implies +16 K_{\mathrm{sym}}(C_4) = -10 C_5^{\mathrm{pure}} + 2\pi^2 C_3 \implies K_{\mathrm{sym}}(C_4) = -\frac{5}{8} C_5^{\mathrm{pure}} + \frac{\pi^2}{8} C_3$.

(Certified in `scripts/prove_theorem_2.py`, `data/results_t2.json`.)

---

## 3. Theorem 3 — Continuity Convergence Atlas and Density-Gauge Uniqueness

1. **Norm-convergence hierarchy at a bulk cut $s = 0$ ($J = 1$):**
   - *Spin ($n=0$, `2407.08727v2` Eq. (4)):* $\|j_{1,0}^S\|_{\mathrm{op}}$ sum diverges logarithmically ($\sum_{r\le R} \frac{1}{2r}$), whereas per-cut Hilbert–Schmidt norm squared converges to $\frac{\zeta(3)}{8}$ (and total $D_S(T=\infty) = \frac{\zeta(2)}{8} = \frac{\pi^2}{48} = \frac{v_s^2}{12}$).
   - *Energy ($n=2$, crediting `#6655`):* symmetric cut current $j_{2,0}$ is **operator-norm convergent** via the exact Euler sum $\sum_{x,y\ge 1} \frac{1}{xy(x+y)} = 2\zeta(3)$, giving $\|j_{2,0}\|_{\mathrm{op}} \le \frac{3\sqrt{3}}{4}\zeta(3)$ for $\mathrm{SU}(2)$ (and $\le \frac{3}{2}\zeta(3)$ universally for $\mathrm{SU}(p)$ using $\|U_{abc}\|_{\mathrm{op}} \le 2$; on qubits, $\|iU_{abc}\|_{\mathrm{op}} = \sqrt{3}$).
   - *Third charge ($n=3$):* symmetric density $q_{3,0}$ is **operator-norm convergent** ($\|q_{3,0}\|_{\mathrm{op}} \le 2\sqrt{3}\,\zeta(3)$ for $\mathrm{SU}(2)$, $\le 4\zeta(3)$ universally). Its symmetric continuity current $j_{3,0} = j_{3,0}^{(4)} + j_{3,0}^{(2)}$ is **convergent in both operator norm and Hilbert–Schmidt $L^2$ norm**: shell sums of $j_{3,0}^{(4)}$ decay as $O((\ln r)^2 / r^2)$ (operator norm) and $O(r^{-3})$ ($L^2$), and $j_{3,0}^{(2)}$ satisfies $\sum_{c\neq 0,r} w(r,c) = 0$, $\sum_{a\in\mathbb{Z}} F(a,a+r) = \frac{2}{3r^4} - \frac{\pi^2}{9r^2}$, with decay $O((\ln r)/r^2)$ (operator norm) and $O(r^{-3})$ ($L^2$).
2. **Density-split (gauge) uniqueness (addressing the `#6655` reviewer note):**
   - For $H_2$, a general translation-covariant 2-site split $(w, 1-w)$ shifts $J_2(w) = \frac{3}{8}H_3 + (w-\frac{1}{2})i[H_2, F_2]$ where $F_2 = \sum_{a<b} \mathrm{sdist}(a,b) h_{ab} P_{ab}$. Since $\langle H_3, i[H_2, F_2]\rangle = 0$ and $\|[H_2, i[H_2, F_2]]\|_F > 0$ ($L = 5, 6, 7$), $[H_2, J_2(w)] = 0 \iff w = \frac{1}{2}$.
   - For $H_3$, the 2-parameter zero-sum shift space of 3-site splits $(w_0, w_1, w_2)$ has strictly positive-definite Gram matrix for $[H_2, i[H_2, G_\alpha]]$ on $L = 6$, uniquely selecting $(\frac{1}{3}, \frac{1}{3}, \frac{1}{3})$.
   - For $H_4$, exact SymPy evaluation with slot $0$ anchored at `perm[0] = 0` proves that both $(0\,1)(2\,3)$ and $(0\,2)(1\,3)$ vanish iff $w_1 = w_3$ (opposite-slot equality), demonstrating directly why cyclic symmetry of the density split is algebraically necessary.

---

## 4. Theorem 4 — Exact Finite-Ring Representatives, Dominated Convergence, and Magnon Hydrodynamics

1. **Exact finite-ring commutativity & Yangian invariance:** Replacing $u \mapsto s_L(u) = \frac{L}{\pi}\sin(\pi u/L)$ yields Hermitian ring representatives $H_2^{\mathrm{ring}}, H_3^{\mathrm{ring}}, H_4^{\mathrm{ring}}, H_5^{\mathrm{ring}}$ satisfying $[H_j^{\mathrm{ring}}, H_k^{\mathrm{ring}}] = 0$ and $[H_k^{\mathrm{ring}}, \Lambda^z] = 0$ to machine precision on full Hilbert spaces ($L = 4, 5, 6, 7$) and exact $S^z$ sectors ($L = 8$, $n_\downarrow = 2, 3, 4$).
2. **Dominated convergence (addressing the `#6655` reviewer note):** Anchoring each $k$-tuple immediately after its largest circular gap guarantees that the remaining $k-1$ gaps sum to at most $\frac{k-1}{k}L$. Since $\frac{\sin u}{u}$ is strictly decreasing on $[0, \pi)$,
   $$
   \frac{|s_L(d)|}{|d|} \ge \frac{\sin\!\left(\frac{k-1}{k}\pi\right)}{\frac{k-1}{k}\pi} =: c_k > 0
   $$
   uniformly in $L$ for every chord of the $k$-tuple ($c_3 = \frac{3\sqrt{3}}{4\pi}$, $c_4 = \frac{2\sqrt{2}}{3\pi}$). Therefore every ring kernel is uniformly dominated by $c_k^{-k}$ times the summable rational kernel ($\sum_{x,y\ge 1}\frac{1}{xy(x+y)} = 2\zeta(3)$ for $H_3$; $\sum_{x,y,z\ge 1}\frac{1}{xyz(x+y+z)} = 6\zeta(4) = \frac{\pi^4}{15}$ for monotone 4-cycles in $H_4$), proving convergence in interaction norm per anchored site by Lebesgue's dominated convergence theorem.
3. **1-magnon exact polynomials and hydrodynamic current law ($L = 10, 14, 18, 22$; $p = k - \pi$, $\theta = \pi/L$):**
   $$
   e_2(p) = \tfrac{1}{4}(p^2 - \pi^2), \qquad e_3(p) = -\tfrac{1}{3}p(p^2 - \pi^2), \qquad e_4(p) = \tfrac{1}{4}(p^2 - \pi^2)\!\left(p^2 - \tfrac{\pi^2}{3} - \tfrac{2\theta^2}{3}\right),
   $$
   so with $v(p) = e_2'(p) = \frac{p}{2}$,
   $$
   -v(p)e_2(p) = +\tfrac{3}{8}e_3(p), \qquad -v(p)e_3(p) = +\tfrac{2}{3}e_4(p) + \tfrac{2}{3}\!\left(\tfrac{\pi^2}{3} + \tfrac{2\theta^2}{3}\right)e_2(p) \xrightarrow{L\to\infty} +\tfrac{2}{3}e_4(p) + \tfrac{2\pi^2}{9}e_2(p),
   $$
   matching Theorem 2's Heisenberg current identities $J_{\mathrm{sym}}(H_n) = +i[H_2, X_{\mathrm{sym}}(H_n)]$ identically (and $-v(p)e_4(p) = -\frac{5}{8}e_5(p) + (\frac{\pi^2}{8} + O(\theta^2))e_3(p)$, matching $J_{\mathrm{sym}}(H_4^{\mathrm{pure}})$ and Talstra & Haldane Eq. (32) with the $-\frac{N^2-1}{3}H_2$ subtraction).

---

## 5. Theorem 5 — Structural Contrast with Nearest-Neighbor XXX and $\mathrm{SU}(3)$ Universality

1. **Why nearest-neighbor XXX fails at $n = 3$:** For $H_{\mathrm{XXX}} = \sum_x P_{x,x+1}$ and $Q_3 = i\sum_x [P_{x-1,x}, P_{x,x+1}]$, the exact boost charge is $Q_4 = T_1 + T_2$ (with $T_1 = i\sum_x [P_{x-2,x-1}, q_{3,x}]$, $T_2 = \sum_x P_{x,x+2}$), which satisfies $[H_{\mathrm{XXX}}, Q_4] = 0$. However, the physical continuity current $j_{3,x} = 2P_{x-1,x} + i[P_{x-2,x-1}, q_{3,x}]$ (satisfying $j_{3,x} - j_{3,x+1} = i[H_{\mathrm{XXX}}, q_{3,x}]$) sums to
   $$
   J_3^{\mathrm{XXX}} = T_1 + 2H_{\mathrm{XXX}} = Q_4 + 2H_{\mathrm{XXX}} - T_2,
   $$
   so $[H_{\mathrm{XXX}}, J_3^{\mathrm{XXX}}] = -[H_{\mathrm{XXX}}, T_2] \neq 0$. Moreover, any gauge shift $q_{3,x} \mapsto q_{3,x} + (f_x - f_{x+1})$ adds $i[H_{\mathrm{XXX}}, F]$, whose diagonal matrix elements in the exact eigenbasis vanish identically; exact diagonalization of the XXX transfer matrix ($L = 6, 7, 8$, $n_\downarrow = 3$) certifies that the diagonal part of $J_3^{\mathrm{XXX}} - Q_4$ has a large nonzero residual orthogonal to $\operatorname{span}\{1, H_{\mathrm{XXX}}, Q_4\}$ (and $Q_6$ check recorded on $L = 8$), reflecting Bethe velocity dressing in XXX (`arXiv:1910.12833v2`, `arXiv:1908.07320v1`) versus the undressed Dunkl–Jacobi structure in Haldane–Shastry.
2. **Higher-rank $\mathrm{SU}(p)$ universality:** Because Theorems 1–4 are identities in the symmetric-group algebra $\mathbb{C}[S_N]$ independent of the spin dimension $p$, they hold identically for all $\mathrm{SU}(p)$ ($p \ge 2$) Haldane–Shastry chains. Explicit $\mathrm{SU}(3)$ matrix checks verify $[H_j^{\mathrm{ring}}, H_k^{\mathrm{ring}}] = 0$ on $L = 4$ ($\dim = 81$, $2 \le j < k \le 4$) and $L = 5$ ($\dim = 243$, $2 \le j < k \le 5$).
3. **Yangian $Q_1^z = \Lambda^z$ summability:** The density $q_{1,x} = \sum_{y\neq x}(x-y)^{-1}\mathbf{z}\cdot(\mathbf{S}_x\times\mathbf{S}_y)$ diverges in operator norm ($\sum_{r\ge 1} r^{-1} = \infty$) yet converges in Hilbert–Schmidt $L^2$ norm ($\sum_{r\neq 0} \frac{1}{8r^2} = \frac{\pi^2}{24}$).
