# Proofs and Analytical Derivations for PC-1686 (Partial Result)

## 1. Scope and Credit to Earlier Work

Problem **PC-1686** asks whether the two empirical vacuum-integral patterns noticed by Bern et al. (2018), *Phys. Rev. D* **98**, 086021 (`arXiv:1804.09311v1`, Sec. VII), persist at higher loops (or can be proved for all $L$ or refuted):

- **Pattern (i) (cross-loop consistency):** Extracting the $L'$-loop subdiagrams of lowest critical dimension from the leading-UV $L$-loop vacuum combination and reducing to the $L'$-loop master basis reproduces, up to overall normalization, the leading-UV $L'$-loop vacuum combination.
- **Pattern (ii) (symmetry factors):** In a suitable basis, the relative master-integral coefficients equal $\pm 1/|\mathrm{Aut}(G)|$.

We explicitly credit accepted community submission **`#6208`** (`PCR-6208`, Xinyi Bai, 24 Dec 2026), which analyzed planar (leading-color) $\mathcal{N}=4$ sYM for $L \ge 7$ via $f$-graphs, proved basis-dependence of (i) and basis-class failure of (ii) at $L=7$, and enumerated 7 bridgeless scalar weighted-girth-$\ge 4$ graphs at 6-loop $\mathcal{N}=8$ SUGRA ($D_c=13/3$) noting none contains $M_8$.

We address strictly **new**, complementary parts explicitly left open by `#6208` and the `PC-1686` card: all-loop combinatorics (Theorem 1), six-loop $\mathcal{N}=8$ SUGRA with $d_{\mathrm{num}}=1,2$ numerator topologies (Theorems 2 & 5), exact Baikov maximal-cut factorization and $D$-dependent single-dot reduction for $Q_3$ and $M_8$ (Theorem 3), and exact $SU(N_c)$ color algebra plus primary-source audit incorporating Bargheer & Bekov (2026), *Phys. Rev. D* **114**, 045008 (`arXiv:2511.21807v3`, 22 Sep 2026) (Theorem 4 & Section 7).

---

## 2. Theorem 1 — All-$L$ Orbit-Stabilizer Cross-Loop Identity, Universal Cubic Sum Rule, and Exact $L=2$ $D=7$ Sunset Ratio (`scripts/prove_theorem_1.py`)

**Proposition 1a (Orbit-Stabilizer Identity).** Let $\mathcal{B}_L$ and $\mathcal{B}_{L-1}$ be finite sets of isomorphism classes of weighted vacuum multigraphs, and let $S_{L \to L-1}(G) = \sum_H m(G, H) H$ sum over all leading-order single-edge deletions (with degree-2 vertex smoothing summing propagator weights). Let $N_{\mathrm{add}}(H \to G)$ be the number of unordered pairs of edge-subdivision loci in $H$ (for cubic graphs, non-adjacent edge pairs; for 2-dotted graphs, the dotted edge pair) whose subdivision and joining by a new edge produces a graph isomorphic to $G$. By double-counting pairs $(G, e) \leftrightarrow (H, \{e_1, e_2\})$,

$$\frac{m(G, H)}{|\mathrm{Aut}(G)|} = \frac{1}{|\mathrm{Aut}(G, e)|} = \frac{N_{\mathrm{add}}(H \to G)}{|\mathrm{Aut}(H)|}.$$

Hence, for $c_G = \sigma_G / |\mathrm{Aut}(G)|$, Pattern (i)+(ii) under $S_{L \to L-1}$ holds with proportionality constant $\lambda \neq 0$ if and only if

$$\sum_{G \in \mathcal{B}_L} \sigma_G \, N_{\mathrm{add}}(H \to G) = \lambda \, \sigma_H \qquad \forall H \in \mathcal{B}_{L-1}.$$

*Verification:* Exact bipartite-incidence graph-isomorphism checks reproduce all automorphism orders and transition matrices of Bern et al. (2018) Eqs. (7.2)–(7.13): $|\mathrm{Aut}| = (4,4)$ at $L=2$, $(6,2)$ at $L=3$, $(4,2,4)$ at $L=4$, $(48,16)$ for $L=5$ $\mathcal{N}=8$ SUGRA ($Q_3, M_8$), and $(4,2,4)$ for $L=5$ subleading $\mathcal{N}=4$ sYM ($V_{5a}, V_{5b}, V_{5c}$). Proportionality holds with $\lambda_{5\to 4}^{\mathrm{SUGRA}} = 1$, $\lambda_{5\to 4}^{\mathrm{sYM}} = 1$, $\lambda_{4\to 3} = 3$, $\lambda_{4\to 2} = 2$, and $\lambda_{3\to 2} = 4$. For $L=4 \to L=5$ SUGRA, $N_{\mathrm{add}}(V_{4a}\to Q_3) = N_{\mathrm{add}}(V_{4b}\to M_8) = N_{\mathrm{add}}(V_{4c}\to M_8) = 1$ (all others $0$).

**Proposition 1b (Universal Cubic Girth-$\ge 4$ Sum Rule).** Every connected $(L-1)$-loop simple cubic graph $H$ ($L \ge 5$) has $V = 2(L-2)$ vertices and $E = 3(L-2)$ edges. Since no two edges incident to a common vertex may be joined without creating a triangle, the number of admissible non-adjacent unordered edge pairs is

$$\lambda_L = \binom{3L-6}{2} - 2(L-2)\binom{3}{2} = \frac{3}{2}(L-2)(3L-11),$$

independent of the topology of $H$. Values: $\lambda_4=3$, $\lambda_5=18$, $\lambda_6=42$, $\lambda_7=75$, $\lambda_8=117$, $\lambda_9=168$, $\lambda_{10}=228$. Consequently, summing over *all* $L$-loop simple cubic girth-$\ge 4$ graphs with pure positive symmetry factors $+1/|\mathrm{Aut}(G)|$ automatically satisfies Pattern (i)+(ii) on the underlying cubic projection $S_{L \to L-1}^{\mathrm{cubic}}$ onto all $(L-1)$-loop cubic girth-$\ge 4$ graphs (verified explicitly at $L=5$ with $\lambda_5=18$ and at $L=6$ with $\lambda_6=42$).

**Proposition 1c (Exact $L=2$, $D=7$ Sunset Poles).** Using the symmetric 2-loop sunset UV pole residue formula at $D_c = a_1 + a_2 + a_3$,

$$\mathrm{Res}_{\epsilon=0}\,I(a_1, a_2, a_3) = \frac{\Gamma(D_c/2 - a_1)\,\Gamma(D_c/2 - a_2)\,\Gamma(D_c/2 - a_3)}{\Gamma(a_1)\,\Gamma(a_2)\,\Gamma(a_3)\,\Gamma(D_c/2)},$$

we obtain $V(3,3,1) = \pi/10$ and $V(3,2,2) = \pi/15$, exact ratio $V(3,2,2)/V(3,3,1) = 2/3$, and therefore the exact $L=2$ subleading-to-leading $\mathcal{N}=4$ sYM ratio $12(1 + 2/3)/N_c^2 = 20/N_c^2$ (checked to 80 dps in `python-flint` Arb), completing the sequence $N_c^2 R_L$ for $L=2..5$: $20$, $36\zeta_3 = 43.27404851\ldots$ (`1008.3327`), $44.40538395605(2)$ (`1008.3327`), and $45.027\ldots$ (`1207.6666v2`).

---

## 3. Theorem 2 — Complete Six-Loop $\mathcal{N}=8$ SUGRA Weighted-Girth-$\ge 4$ Census & $S_{6\to 5}^{\mathrm{cubic}}$ Sign Vectors (`scripts/prove_theorem_2.py`, `cpp/cross_check.cpp`)

For a 6-loop vacuum graph ($E - V + 1 = 6 \implies E = V + 5$) with minimum degree $\delta \ge 3$ and effective UV weight $W = \sum_e A_e - d_{\mathrm{num}}$, the dilation equation $6 D_c - 2 W = 0$ yields $D_c = 13/3$ at $W = 13$ ($D^8 R^4$), $14/3$ at $W = 14$ ($D^{10} R^4$), and $5$ at $W = 15$ ($D^{12} R^4$).

By exact Turán/Mantel classification ($V=6,7$) and independent symmetry-broken backtracking in Python and zero-warning ISO C++17 ($V=7..10$):

1. **Scalar sector ($d_{\mathrm{num}}=0$, $P=13$, $D_c=13/3$):** Exactly **7** connected bridgeless weighted-girth-$\ge 4$ multigraphs: `3` at $V=6, E=11$ (2 dots on $K_{3,3}$, including `1` parallel-edge `(2,2)` graph with $|\mathrm{Aut}|=24$), `2` at $V=7, E=12$ (1 dot on $K_{3,4}$ or $K_{3,4}-e$, $|\mathrm{Aut}|=12, 4$), and `2` at $V=8, E=13$ (0 dots, $|\mathrm{Aut}|=12, 16$). Confirming and extending `#6208`: **0** contain $M_8$ and **exactly 1** ($V_{8,0}$, bipartite $Q_3$ plus one main diagonal, $|\mathrm{Aut}|=12$) contains $Q_3$.
2. **Quadratic-numerator sector ($d_{\mathrm{num}}=1$, $E=14$, $W=13$, $V=9$):** Exactly **3** simple bridgeless girth-$\ge 4$ graphs (degree sequence $[4, 3^8]$, all 3-edge-connected): `V9_0` ($|\mathrm{Aut}|=16$, $N_{\mathrm{add}}=(0,0)$), `V9_1` ($|\mathrm{Aut}|=2$, $N_{\mathrm{add}}=(24,16)$), and `V9_2` ($|\mathrm{Aut}|=8$, $N_{\mathrm{add}}=(0,8)$). Notice `V9_1/2 + V9_2/8` hits $24(Q_3/48 + M_8/16)$ under $S_{6\to 5}^{\mathrm{cubic}}$ with unique relative sign $(+1, +1)$.
3. **Quartic-numerator / cubic sector ($d_{\mathrm{num}}=2$, $E=15$, $W=13$, $V=10$):** Exactly **6** simple bridgeless cubic girth-$\ge 4$ graphs (all 3-edge-connected):

| Graph | $\|\mathrm{Aut}\|$ | Girth | Bip. | Planar | $(m_{Q_3}, m_{M_8}, m_{\mathrm{oth}})$ | $(N_{\mathrm{add}}(Q_3), N_{\mathrm{add}}(M_8))$ |
|---|---:|---:|:---:|:---:|:---:|:---:|
| `C10_0` | 48 | 4 | yes | no | $(0, 0, 15)$ | $(0, 0)$ |
| `C10_1` | 20 | 4 | no | yes | $(5, 0, 10)$ | $(12, 0)$ |
| `C10_2` | 4 | 4 | no | no | $(2, 5, 8)$ | $(24, 20)$ |
| `C10_3` | 20 | 4 | yes | no | $(0, 5, 10)$ | $(0, 4)$ |
| `C10_4` | 8 | 4 | no | no | $(1, 8, 6)$ | $(6, 16)$ |
| `C10_5` (Petersen) | 120 | 5 | no | no | $(0, 15, 0)$ | $(0, 2)$ |

Every surviving $Q_3$ or $M_8$ deletion places its two dots on **non-adjacent** edges (`adj0`). Totals satisfy $\sum N_{\mathrm{add}}(Q_3) = \sum N_{\mathrm{add}}(M_8) = 42 = \lambda_6$. Every natural subclass fails $S_{6\to 5}^{\mathrm{cubic}}$ individually: bipartite $(0, 4)$, non-bipartite $(42, 38)$, planar $(12, 0)$, girth $\ge 5$ Petersen $(0, 2)$. Among all $3^6 = 729$ sign vectors $\sigma \in \{-1,0,+1\}^6$, **42** are nonzero solutions, **8** have all $\sigma_i \in \{\pm 1\}$ ($\lambda \in \{\pm 6, \pm 42\}$), and up to invisible `C10_0` there are **3** pure-positive $\{0,1\}$ solutions: $\{C_{10,2}, C_{10,3}\}$ ($\lambda=24$), $\{C_{10,1}, C_{10,4}, C_{10,5}\}$ ($\lambda=18$), and $\{C_{10,1..5}\}$ ($\lambda=42$).

---

## 4. Theorem 3 — Exact Baikov Maximal-Cut Factorization of $Q_3$ and $M_8$ & $D$-Rational Single-Dot Reduction (`scripts/prove_theorem_3.py`)

For both 5-loop $\mathcal{N}=8$ SUGRA master topologies ($V=8, E=12$, 3 ISPs $y_1, y_2, y_3$), we construct the exact $15 \times 15$ momentum-Gram transformation over $\mathbb{Q}$ and evaluate $B_0(y_1, y_2, y_3) = \det(\ell_i \cdot \ell_j)|_{z_1=\dots=z_{12}=0}$ and all 12 derivatives $\partial_{z_e} B|_{z=0}$ via Jacobi's formula:

- **$Q_3$** (ISPs $\ell_0\cdot\ell_1, \ell_0\cdot\ell_2, \ell_2\cdot\ell_4$):
  $$B_{Q_3}(y_1, y_2, y_3) = -2 y_2 y_3 (y_1 - y_2)(y_1 y_2 - y_1 y_3 - y_2^2),$$
  5 terms, degree 5, $12/12$ nonzero $\partial_{z_e} B|_{z=0}$, irreducible quadric at $y_3=1$.
- **$M_8$** (ISPs $\ell_0\cdot\ell_2, \ell_0\cdot\ell_3, \ell_1\cdot\ell_3$):
  $$B_{M_8}(y_1, y_2, y_3) = -2 y_1 y_2 y_3 (y_1 - y_2)(y_2 - y_3),$$
  4 terms, degree 5, $12/12$ nonzero $\partial_{z_e} B|_{z=0}$, **completely factored into 5 linear forms**.

On the bounded positivity chamber $0 < y_1 < y_2 < y_3 = 1$, $B_{M_8}(y_1, y_2, 1) = 2 y_1 y_2 (y_2 - y_1)(1 - y_2) > 0$, yielding the exact closed-form Beta-function integral (with $\gamma = (D-6)/2 = -3/5$ at $D_c = 24/5$):

$$\mathcal{I}_{M_8}^{\mathrm{MC}}\!\left(\tfrac{24}{5}\right) = 2^{-3/5}\,B\!\left(\tfrac{2}{5}, \tfrac{2}{5}\right) B\!\left(\tfrac{1}{5}, \tfrac{2}{5}\right) = 19.06616752719002714870612\ldots$$

verified to $1.59\times 10^{-39}$ against smooth power-substituted 40-dps `mpmath.quad`. By Cauchy's residue theorem $\operatorname{Res}_{z_e=0}[N_1(y) B^\gamma / z_e^2] = +\gamma \operatorname{Res}_{z_e=0}[N_1(y)(\partial_{z_e} B / B) B^\gamma / z_e]$, single-dot degree-1 ISP numerators on $M_8$ yield exact non-constant rational functions of $D$:
- Rung $e_8 = (0,4)$ with $q_{e_8} = y_2/(2 y_1 y_3)$: $N_1=y_3 \implies \frac{D-5}{2} = -\frac{1}{10}$ at $D=24/5$ (vanishes at $D=5$); $N_1=y_1 \implies \frac{(D-6)(3D-14)}{8(2D-9)} = -\frac{1}{10}$ at $D=24/5$.
- Rim $e_0 = (0,1)$ with $q_{e_0} = 1/(2(y_1-y_2))$: $N_1=y_3 \implies -\frac{2(D-5)^2}{3D-16} = +\frac{1}{20}$ at $D=24/5$ (double zero at $D=5$, pole at $D=16/3$).

This quantifies the explicit $D$-dependence mechanism discussed qualitatively in Bern et al. (2018) Sec. VII.C. Traceless $SL(5)$ generators $\mathcal{O}_{ij}$ ($i \neq j$) and $\mathcal{O}_{ii}-\mathcal{O}_{jj}$ remain identically $D$-free, while the dilation condition fixes $D_c(5)=24/5, 26/5$ and $D_c(6)=13/3, 14/3, 5$.

---

## 5. Theorem 4 — Exact $SU(N_c)$ Color-Algebra Engine (`scripts/prove_theorem_4.py`)

We implement an exact treewidth-greedy $SU(N_c)$ Fierz contraction engine for $\prod_v \tilde f^{abc}$ with $\tilde f^{abc} = \mathrm{Tr}([T^a, T^b]T^c)$ and $\mathrm{Tr}(T^a T^b) = \delta^{ab}$ (dropping length-1 traces since $\mathrm{Tr}(T^a)=0$), and verify it numerically against explicit $SU(2)$ and $SU(3)$ generator matrices (`maxerr` $2.84\times 10^{-14}$ for $SU(2)$, $2.13\times 10^{-14}$ for $SU(3)$). It reproduces the exact color factors of `t12`, the 1-loop box, the 2-loop planar/nonplanar double-boxes $P_2, NP_2$, and the 3-loop planar ladder $P_3$, verifying the exact leading double-trace ladder sequence $2^{L+1}-2 = (2, 6, 14)$ for $L=1,2,3$.

*(Archival 752-graph `N4YM_5loop.m` and 930-graph `arXiv:2511.21807v3` full-dataset Slurm runs were queued in `64171994` / packed onto `64172399`; this self-contained package does not redistribute third-party `.m` or `.txt` files.)*

---

## 6. Theorem 5 — Joint $S_{6\to 5}^{\mathrm{cubic}} + S_{6\to 4}^{\mathrm{cubic}}$ Farkas No-Go Theorems & Two-Block Restoration (`scripts/prove_theorem_5.py`)

Evaluating all $\binom{E}{2}$ two-edge deletions (with degree-2 smoothing) onto the two simple 4-loop cubic topologies $\{\mathrm{prism}, K_{3,3}\}$ — whose leading-UV target ratio is $(1/4 + 1/2) : 1/4 = 3 : 1$ — produces exact differences $p_G - 3 k_G$:

- **Pure $C_{10}$ ($V=10, E=15$, $d_{\mathrm{num}}=2$):** $p_G - 3 k_G = [0, 50, 7, 10, 0, 15] \ge 0$ for *all six* graphs, vanishing only on $\{C_{10,0}, C_{10,4}\}$. Hence **no** non-negative linear combination $\sum c_i G_i$ ($c_i \ge 0$, even violating Pattern (ii)) can match both $S_{6\to 5}^{\mathrm{cubic}} \propto Q_3/48 + M_8/16$ and $S_{6\to 4}^{\mathrm{cubic}} \propto 3\,\mathrm{prism} + K_{3,3}$ (since $C_{10,4}$ has $N_{\mathrm{add}}$ difference $6 - 16 = -10$, forcing $c_4=0$, leaving only $C_{10,0}$ with $N_{\mathrm{add}}=(0,0)$). Furthermore, across all $3^6 = 729$ signed vectors $\sigma \in \{-1,0,+1\}^6$, **0** satisfy both simultaneously.
- **Pure $V_9$ ($V=9, E=14$, $d_{\mathrm{num}}=1$):** $p_G - 3 k_G = [-4, -1, -2] < 0$ strictly for *all three* graphs. Hence **no** non-negative linear combination hits $\mathrm{prism}:K_{3,3} = 3:1$.
- **Pure $V_8$ ($V=8, E=13$, $d_{\mathrm{num}}=0$):** $p_G - 3 k_G = [-3, -4] < 0$ strictly for *both* graphs.
- **Mixed $C_{10} + V_9$ unit-symmetry-factor sums:** Across all $3^9 = 19,683$ sign vectors $\sigma \in \{-1,0,+1\}^9$ (allowing either relative sign between $6\to 5$ and $6\to 4$), **0** satisfy both conditions simultaneously.
- **Two-block positive restoration:** Allowing a single positive relative weight $\alpha$ between the $d_{\mathrm{num}}=2$ cubic block and the $d_{\mathrm{num}}=1$ contact block $(V_{9,1}/2 + V_{9,2}/8)$ ($\Delta_{V_9} = -3/4$) restores exact simultaneous consistency for all three pure-positive $C_{10}$ solutions: $\alpha = 3$ for $\{C_{10,2}, C_{10,3}\}$, $\alpha = 7/2$ for $\{C_{10,1}, C_{10,4}, C_{10,5}\}$, and $\alpha = 13/2$ for $\{C_{10,1..5}\}$.
- **2-dot orbit bijection:** Every one of the $3 + 6 = 9$ non-adjacent 2-dot orbits on $Q_3$ and $M_8$ arises from a *unique* graph in $\{C_{10,1..5}\}$.

**Scope caveat:** Because $S_{6\to 5}^{\mathrm{cubic}}$ and $S_{6\to 4}^{\mathrm{cubic}}$ project onto the underlying simple cubic topologies modulo dots, triangles, and full $D=24/5, 11/2$ IBP reductions, these Farkas no-go theorems rule out pure single-sector *underlying-cubic* symmetry-factor solutions — they do **not** refute PC-1686 for the full numerator-dressed, IBP-reduced six-loop $\mathcal{N}=8$ supergravity amplitude.

---

## 7. Dynamic Primary-Source Audit (`scripts/audit_literature.py`)

All `12` `checked_by_calculation` entries evaluate dynamically with zero hardcoded verification booleans (`4` programmatically flagged: `AUD-05` `1210.7709` sum `+48` vs `1804.09311` sum `-84` after IBP/normalization, `AUD-06` $L=5$ critical-dimension split `24/5` vs `26/5`, `AUD-07` subleading weight sum `24` at $L=2$ vs `48` at $L=3..5$, and `AUD-12` Eq. (7.15) IBP weight shift `3/4` vs `6/5`), plus `16` `manual_reading_only` entries. Unflagged checks match `1804.09311` Eq. (6.11) (`-17.8804` vs `-17.9`), `1207.6666v2` Eq. (6) (`45.0272` vs `45.0`), `1008.3327` (`36\zeta_3 = 43.27405` vs `43.274`), exact $L=2$ ratio `20`, and `2511.21807v3` Table I, Eq. (24) (`427.40556` vs `427.406`, visually confirming denominator `/4` on PNG p. 5), and Appendix A (`-69.9926` vs `-69.993`, `36.6401` vs `36.64`).
