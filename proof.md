# Proofs and Analytical Derivations for PC-1686 (Partial Result)

## 1. Scope and Credit to Earlier Work

Problem **PC-1686** asks whether the two empirical vacuum-integral patterns noticed by Bern et al. (2018), *Phys. Rev. D* **98**, 086021 (`arXiv:1804.09311v1`, Sec. VII), persist at higher loops (or can be proved for all $L$ or refuted):

- **Pattern (i) (cross-loop consistency):** Extracting the $L'$-loop subdiagrams of lowest critical dimension from the leading-UV $L$-loop vacuum combination and reducing to the $L'$-loop master basis reproduces, up to overall normalization, the leading-UV $L'$-loop vacuum combination.
- **Pattern (ii) (symmetry factors):** In a suitable basis, the relative master-integral coefficients equal $\pm 1/|\mathrm{Aut}(G)|$.

We explicitly credit accepted community submission **`#6208`** (`PCR-6208`, Xinyi Bai, 24 Dec 2026), which analyzed planar (leading-color) $\mathcal{N}=4$ sYM for $L \ge 7$ via $f$-graphs, proved basis-dependence of (i) and basis-class failure of (ii) at $L=7$, and enumerated 7 bridgeless scalar weighted-girth-$\ge 4$ graphs at 6-loop $\mathcal{N}=8$ SUGRA ($D_c=13/3$) noting none contains $M_8$.

We address strictly **new**, complementary parts explicitly left open by `#6208` and the `PC-1686` card: all-loop combinatorics (Theorem 1), six-loop $\mathcal{N}=8$ SUGRA scalar census plus the undotted simple-graph strata at $d_{\mathrm{num}}=1,2$ and associated pure graph-counting projections (Theorems 2 & 5), exact Baikov maximal-cut factorization and $D=24/5$ projective single-dot chamber ratios for $Q_3$ and $M_8$ (Theorem 3), and exact $SU(N_c)$ color algebra plus primary-source audit incorporating Bargheer & Bekov (2026), *Phys. Rev. D* **114**, 045008 (`arXiv:2511.21807v3`, 22 Sep 2026) (Theorem 4 & Section 7).

---

## 2. Theorem 1 — All-$L$ Orbit-Stabilizer Cross-Loop Identity, Universal Cubic Sum Rule, and Exact $L=2$ $D=7$ Sunset Ratio (`scripts/prove_theorem_1.py`)

**Proposition 1a (Orbit-Stabilizer Identity — Sum Over Edge Orbits).** Let $\mathcal{B}_L$ and $\mathcal{B}_{L-1}$ be finite sets of isomorphism classes of weighted vacuum multigraphs, and let $S_{L \to L-1}(G) = \sum_H m(G, H) H$ sum over all leading-order single-edge deletions (with degree-2 vertex smoothing summing propagator weights). Let $\mathcal{P}(G, H) = \bigsqcup_{a=1}^{r} \mathcal{O}_a$ be the partition of admissible deleted edges $e \in E_{\mathrm{lead}}(G)$ (yielding a graph isomorphic to $H$) into distinct $\mathrm{Aut}(G)$-orbits with representatives $e_1, \dots, e_r$, so $m(G, H) = \sum_{a=1}^r |\mathcal{O}_a|$. Under the bijection with inverse edge insertions (subdividing a pair of loci in $H$ and joining them by a new edge — for cubic graphs, unordered non-adjacent edge pairs $\{f_1, f_2\}$; for the 2-dotted graphs $V_{4a}, V_{4b}, V_{4c} \to Q_3, M_8$, the unique pair of dotted edges), each orbit $\mathcal{O}_a$ corresponds to a distinct $\mathrm{Aut}(H)$-orbit $\widetilde{\mathcal{O}}_a$ with representative $\{f_{1,a}, f_{2,a}\}$ and isomorphic stabilizer $\mathrm{Aut}(G, e_a) \cong \mathrm{Aut}(H, \{f_{1,a}, f_{2,a}\})$ (stabilizers of the unordered edge $e_a$ and unordered pair $\{f_{1,a}, f_{2,a}\}$, respectively). With $N_{\mathrm{add}}(H \to G) = \sum_{a=1}^r |\widetilde{\mathcal{O}}_a|$, Orbit-Stabilizer gives per orbit

$$\frac{|\mathcal{O}_a|}{|\mathrm{Aut}(G)|} = \frac{1}{|\mathrm{Aut}(G, e_a)|} = \frac{1}{|\mathrm{Aut}(H, \{f_{1,a}, f_{2,a}\})|} = \frac{|\widetilde{\mathcal{O}}_a|}{|\mathrm{Aut}(H)|},$$

and summing over all $r$ orbits yields

$$\frac{m(G, H)}{|\mathrm{Aut}(G)|} = \sum_{a=1}^{r} \frac{1}{|\mathrm{Aut}(G, e_a)|} = \frac{N_{\mathrm{add}}(H \to G)}{|\mathrm{Aut}(H)|}.$$

When $r = 1$ (a single edge orbit), the middle sum reduces to a single term $1/|\mathrm{Aut}(G, e)|$; when $r > 1$, the single-term equality fails. For example, in `C10_2` ($|\mathrm{Aut}|=4$) $\to$ `M8` ($|\mathrm{Aut}|=16$), $m(C_{10,2}, M_8) = 5$ decomposes into $r = 3$ distinct edge orbits of sizes $(1, 2, 2)$ with stabilizers $(4, 2, 2)$, matching the $3$ non-adjacent edge-pair orbits of $M_8$ of sizes $(4, 8, 8)$ (`((0,4),(1,5))`, `((0,1),(2,3))`, `((0,1),(3,4))`): per orbit $\frac{1}{4}=\frac{1}{4}=\frac{4}{16}$ and $\frac{2}{4}=\frac{1}{2}=\frac{8}{16}$, and summed $\frac{1+2+2}{4} = \frac{5}{4} = \frac{1}{4}+\frac{1}{2}+\frac{1}{2} = \frac{4+8+8}{16} = \frac{20}{16}$. By contrast, `C10_4` $\to$ `M8` has $r=1$ (`m=8`, `|Aut|=8`, `stab=1`, `N_add=16`): $\frac{8}{8} = \frac{1}{1} = \frac{16}{16}$.

Hence, for $c_G = \sigma_G / |\mathrm{Aut}(G)|$, Pattern (i)+(ii) under $S_{L \to L-1}$ holds with proportionality constant $\lambda \neq 0$ if and only if

$$\sum_{G \in \mathcal{B}_L} \sigma_G \, N_{\mathrm{add}}(H \to G) = \lambda \, \sigma_H \qquad \forall H \in \mathcal{B}_{L-1}.$$

*Verification:* Exact bipartite-incidence graph-isomorphism checks reproduce all automorphism orders and transition matrices of Bern et al. (2018) Eqs. (7.2)–(7.13): $|\mathrm{Aut}| = (4,4)$ at $L=2$, $(6,2)$ at $L=3$, $(4,2,4)$ at $L=4$, $(48,16)$ for $L=5$ $\mathcal{N}=8$ SUGRA ($Q_3, M_8$), and $(4,2,4)$ for $L=5$ subleading $\mathcal{N}=4$ sYM ($V_{5a}, V_{5b}, V_{5c}$). Proportionality holds with $\lambda_{5\to 4}^{\mathrm{SUGRA}} = 1$, $\lambda_{5\to 4}^{\mathrm{sYM}} = 1$, $\lambda_{4\to 3} = 3$, $\lambda_{4\to 2} = 2$, and $\lambda_{3\to 2} = 4$. For $L=4 \to L=5$ SUGRA (all single-orbit, $r=1$), $N_{\mathrm{add}}(V_{4a}\to Q_3) = N_{\mathrm{add}}(V_{4b}\to M_8) = N_{\mathrm{add}}(V_{4c}\to M_8) = 1$ (all others $0$). Direct orbit-by-orbit verification is recorded in `data/results_t1.json` (`orbit_decomposition_Prop1a`) for `C10_2 -> M8` ($r=3$), `C10_2 -> Q3` ($r=1$), `C10_4 -> M8` ($r=1$), and `Q3, M8 -> V4a, V4b, V4c` ($r=1$ each).

**Proposition 1b (Universal Cubic Girth-$\ge 4$ Graph-Counting Sum Rule).** *Pure graph-counting statement only.* Every connected $(L-1)$-loop simple cubic graph $H$ ($L \ge 5$) has $V = 2(L-2)$ vertices and $E = 3(L-2)$ edges. Since no two edges incident to a common vertex may be joined without creating a triangle, the number of unordered non-adjacent edge pairs is

$$\lambda_L = \binom{3L-6}{2} - 2(L-2)\binom{3}{2} = \frac{3}{2}(L-2)(3L-11),$$

independent of the topology of $H$. Values: $\lambda_4=3$, $\lambda_5=18$, $\lambda_6=42$, $\lambda_7=75$, $\lambda_8=117$, $\lambda_9=168$, $\lambda_{10}=228$. Consequently, summing over *all* $L$-loop simple cubic girth-$\ge 4$ graphs with weights $+1/|\mathrm{Aut}(G)|$ automatically satisfies the unweighted single-edge-deletion graph-counting identity $S_{L \to L-1}^{\mathrm{cubic}}\!\left(\sum_G G/|\mathrm{Aut}(G)|\right) = \lambda_L \sum_H H/|\mathrm{Aut}(H)|$ over all $(L-1)$-loop simple cubic girth-$\ge 4$ graphs (verified explicitly at $L=5$ with $\lambda_5=18$ and at $L=6$ with $\lambda_6=42$). *Scope:* This is strictly a graph-counting identity ignoring propagator dots, numerators, and IBP reductions; we do **not** claim it gives a necessary or sufficient condition for patterns (i)/(ii) of a physical amplitude (cf. Bern et al. 2018 Sec. VII, which keeps only deletions of the most-dotted propagators and checks consistency after IBP reduction).

**Proposition 1c (Exact $L=2$, $D=7$ Sunset Poles).** Using the symmetric 2-loop sunset UV pole residue formula at $D_c = a_1 + a_2 + a_3$,

$$\mathrm{Res}_{\epsilon=0}\,I(a_1, a_2, a_3) = \frac{\Gamma(D_c/2 - a_1)\,\Gamma(D_c/2 - a_2)\,\Gamma(D_c/2 - a_3)}{\Gamma(a_1)\,\Gamma(a_2)\,\Gamma(a_3)\,\Gamma(D_c/2)},$$

we obtain $V(3,3,1) = \pi/10$ and $V(3,2,2) = \pi/15$, exact ratio $V(3,2,2)/V(3,3,1) = 2/3$, and therefore the exact $L=2$ subleading-to-leading $\mathcal{N}=4$ sYM ratio $12(1 + 2/3)/N_c^2 = 20/N_c^2$ (checked to 80 dps in `python-flint` Arb), completing the sequence $N_c^2 R_L$ for $L=2..5$: $20$, $36\zeta_3 = 43.27404851\ldots$ (`1008.3327`), $44.40538395605(2)$ (`1008.3327`), and $45.027\ldots$ (`1207.6666v2`).

---

## 3. Theorem 2 — Six-Loop $\mathcal{N}=8$ SUGRA Census (Complete Scalar Sector; Undotted Simple Graphs Only for $d_{\mathrm{num}}=1,2$) & $S_{6\to 5}^{\mathrm{cubic}}$ Graph-Counting Sign Vectors (`scripts/prove_theorem_2.py`, `cpp/cross_check.cpp`)

For a 6-loop vacuum graph ($E - V + 1 = 6 \implies E = V + 5$) with minimum degree $\delta \ge 3$ and effective UV weight $W = \sum_e A_e - d_{\mathrm{num}}$, the dilation equation $6 D_c - 2 W = 0$ yields $D_c = 13/3$ at $W = 13$ ($D^8 R^4$), $14/3$ at $W = 14$ ($D^{10} R^4$), and $5$ at $W = 15$ ($D^{12} R^4$).

By exact Turán/Mantel classification ($V=6,7$) and independent symmetry-broken backtracking in Python and zero-warning ISO C++17 ($V=8..10$):

1. **Scalar sector ($d_{\mathrm{num}}=0$, $P=13$, $D_c=13/3$ — *complete*):** For $V \le 5$, $E = V+5$ forces at least $E - \lfloor V^2/4\rfloor$ parallel edges beyond the Mantel triangle-free bound, each costing excess $\ge 2$ to maintain weighted girth $\ge 4$ (a 2-cycle needs $w_1+w_2 \ge 4$), exceeding the available excess $P-E = 8-V$; for $V \ge 9$, $E = V+5 \ge 14 > P = 13$. Hence $V \in \{6,7,8\}$ exhausts the scalar sector, giving **exactly 7** connected bridgeless weighted-girth-$\ge 4$ multigraphs ($\delta \ge 3$): `3` at $V=6, E=11$ (2 dots on $K_{3,3}$, including `1` parallel-edge `(2,2)` graph with $|\mathrm{Aut}|=24$), `2` at $V=7, E=12$ (1 dot on $K_{3,4}$ or $K_{3,4}-e$, $|\mathrm{Aut}|=12, 4$), and `2` at $V=8, E=13$ (0 dots, $|\mathrm{Aut}|=12, 16$). Confirming and extending `#6208`: **0** contain $M_8$ and **exactly 1** ($V_{8,0}$, bipartite $Q_3$ plus one main diagonal, $|\mathrm{Aut}|=12$) contains $Q_3$.
2. **Undotted simple-graph stratum at $d_{\mathrm{num}}=1$ ($V=9, E=14, 0\text{ dots}, W=13$):** With zero dots and $\delta \ge 3$, the degree sequence $[4, 3^8]$ is unique, yielding **exactly 3** simple bridgeless girth-$\ge 4$ graphs (all 3-edge-connected): `V9_0` ($|\mathrm{Aut}|=16$, $N_{\mathrm{add}}=(0,0)$), `V9_1` ($|\mathrm{Aut}|=2$, $N_{\mathrm{add}}=(24,16)$), and `V9_2` ($|\mathrm{Aut}|=8$, $N_{\mathrm{add}}=(0,8)$). Under the unweighted graph-counting projection $S_{6\to 5}^{\mathrm{cubic}}$, `V9_1/2 + V9_2/8` hits $24(Q_3/48 + M_8/16)$ with unique relative sign $(+1, +1)$. **Omitted dotted sectors:** This list covers *only* the undotted simple graphs ($V=9, E=14$); it does **not** enumerate dotted $d_{\mathrm{num}}=1$ sectors with $V \le 8$ (e.g., $Q_3$ plus a main diagonal at $V=8, E=13$ with one dot on the diagonal and $d_{\mathrm{num}}=1$ also has $W = 14-1 = 13$, weighted girth $4$, $\delta \ge 3$, and is bridgeless — verified programmatically in `prove_theorem_2.py` — as do further dotted topologies at $V=8,7,6$).
3. **Undotted simple-graph stratum at $d_{\mathrm{num}}=2$ ($V=10, E=15, 0\text{ dots}, W=13$, cubic):** With zero dots and $\delta \ge 3$, the cubic degree sequence $[3^{10}]$ is unique, yielding **exactly 6** simple bridgeless cubic girth-$\ge 4$ graphs (all 3-edge-connected; dotted $d_{\mathrm{num}}=2$ sectors with $V \le 9$ are *not* enumerated here):

| Graph | $\|\mathrm{Aut}\|$ | Girth | Bip. | Planar | $(m_{Q_3}, m_{M_8}, m_{\mathrm{oth}})$ | $(N_{\mathrm{add}}(Q_3), N_{\mathrm{add}}(M_8))$ |
|---|---:|---:|:---:|:---:|:---:|:---:|
| `C10_0` | 48 | 4 | yes | no | $(0, 0, 15)$ | $(0, 0)$ |
| `C10_1` | 20 | 4 | no | yes | $(5, 0, 10)$ | $(12, 0)$ |
| `C10_2` | 4 | 4 | no | no | $(2, 5, 8)$ | $(24, 20)$ |
| `C10_3` | 20 | 4 | yes | no | $(0, 5, 10)$ | $(0, 4)$ |
| `C10_4` | 8 | 4 | no | no | $(1, 8, 6)$ | $(6, 16)$ |
| `C10_5` (Petersen) | 120 | 5 | no | no | $(0, 15, 0)$ | $(0, 2)$ |

Every surviving $Q_3$ or $M_8$ deletion places its two dots on **non-adjacent** edges (`adj0`). Totals satisfy $\sum N_{\mathrm{add}}(Q_3) = \sum N_{\mathrm{add}}(M_8) = 42 = \lambda_6$. As a **pure graph-counting statement** on the undotted cubic set $\{C_{10,0..5}\}$ (dots ignored, no IBP reduction), every natural subclass fails $S_{6\to 5}^{\mathrm{cubic}}$ balance individually: bipartite $(0, 4)$, non-bipartite $(42, 38)$, planar $(12, 0)$, girth $\ge 5$ Petersen $(0, 2)$; among all $3^6 = 729$ sign vectors $\sigma \in \{-1,0,+1\}^6$, **42** are nonzero solutions, **8** have all $\sigma_i \in \{\pm 1\}$ ($\lambda \in \{\pm 6, \pm 42\}$), and up to invisible `C10_0` there are **3** pure-positive $\{0,1\}$ solutions: $\{C_{10,2}, C_{10,3}\}$ ($\lambda=24$), $\{C_{10,1}, C_{10,4}, C_{10,5}\}$ ($\lambda=18$), and $\{C_{10,1..5}\}$ ($\lambda=42$).

---

## 4. Theorem 3 — Exact Baikov Maximal-Cut Factorization of $Q_3$ and $M_8$ & $D=24/5$ Projective Single-Dot Chamber Ratios (`scripts/prove_theorem_3.py`)

For both 5-loop $\mathcal{N}=8$ SUGRA master topologies ($V=8, E=12$, 3 ISPs $y_1, y_2, y_3$), we construct the exact $15 \times 15$ momentum-Gram transformation over $\mathbb{Q}$ and evaluate $B_0(y_1, y_2, y_3) = \det(\ell_i \cdot \ell_j)|_{z_1=\dots=z_{12}=0}$ and all 12 derivatives $\partial_{z_e} B|_{z=0}$ via Jacobi's formula:

- **$Q_3$** (ISPs $\ell_0\cdot\ell_1, \ell_0\cdot\ell_2, \ell_2\cdot\ell_4$):
  $$B_{Q_3}(y_1, y_2, y_3) = -2 y_2 y_3 (y_1 - y_2)(y_1 y_2 - y_1 y_3 - y_2^2),$$
  5 terms, degree 5, $12/12$ nonzero $\partial_{z_e} B|_{z=0}$, irreducible quadric at $y_3=1$.
- **$M_8$** (ISPs $\ell_0\cdot\ell_2, \ell_0\cdot\ell_3, \ell_1\cdot\ell_3$):
  $$B_{M_8}(y_1, y_2, y_3) = -2 y_1 y_2 y_3 (y_1 - y_2)(y_2 - y_3),$$
  4 terms, degree 5, $12/12$ nonzero $\partial_{z_e} B|_{z=0}$, **completely factored into 5 linear forms**.

On the positivity chamber $0 < y_1 < y_2 < y_3$, $B_{M_8}(y_1, y_2, y_3) = 2 y_1 y_2 y_3 (y_2 - y_1)(y_3 - y_2) > 0$. The homogeneous scaling weight of the measure-plus-integrand $d^3 y \, B_{M_8}(y)^\gamma$ (with $\gamma = (D-6)/2$) is $5\gamma + 3 = (5D - 24)/2$, which vanishes **if and only if** $D = 24/5$ ($\gamma = -3/5$). **Only at $D = 24/5$** is the chamber integral projectively $GL(1)$-invariant (yielding the same value on all three slices $y_3=1$, $y_1=1$, and $y_2=1$, verified identically in `prove_theorem_3.py`):

$$\mathcal{I}_{M_8}^{\mathrm{MC}}\!\left(\tfrac{24}{5}\right) = 2^{-3/5}\,B\!\left(\tfrac{2}{5}, \tfrac{2}{5}\right) B\!\left(\tfrac{1}{5}, \tfrac{2}{5}\right) = 19.06616752719002714870612\ldots$$

verified to $1.59\times 10^{-39}$ against smooth power-substituted 40-dps `mpmath.quad`. By Cauchy's residue theorem $\operatorname{Res}_{z_e=0}[N_1(y) B^\gamma / z_e^2] = +\gamma \operatorname{Res}_{z_e=0}[N_1(y)(\partial_{z_e} B / B) B^\gamma / z_e]$, the three degree-0 integrands $N_1(y)(\partial_{z_e} B / B)$ give **projectively gauge-invariant** single-dot chamber ratios **at $D = 24/5$** (identical across $y_3=1$, $y_1=1$, and $y_2=1$):
- Rung $e_8 = (0,4)$ with $q_{e_8} = y_2/(2 y_1 y_3)$: $N_1 = y_3 \implies -1/10$; $N_1 = y_1 \implies -1/10$.
- Rim $e_0 = (0,1)$ with $q_{e_0} = 1/(2(y_1-y_2))$: $N_1 = y_3 \implies +1/20$.

**Restriction to $D = 24/5$:** Away from $D = 24/5$, $5\gamma + 3 \neq 0$, so fixing a projective slice is arbitrary and yields incompatible functions of $D$ (e.g., setting $y_1 = 1$ swaps the $y_3 = 1$ expressions $(D-5)/2$ and $(D-6)(3D-14)/(8(2D-9))$ for $N_1 = y_3, y_1$ on $e_8$, and gives $(3D-14)/8$ instead of $-2(D-5)^2/(3D-16)$ for $N_1 = y_3$ on $e_0$, while $y_2=1$ gives $(D-5)/2, (D-5)/2, (5-D)/4$). We make **no** general-$D$ reduction claim and do not claim zeros at $D=5$ or poles at $D=16/3$. Traceless $SL(5)$ generators $\mathcal{O}_{ij}$ ($i \neq j$) and $\mathcal{O}_{ii}-\mathcal{O}_{jj}$ remain identically $D$-free, while the dilation condition fixes $D_c(5)=24/5, 26/5$ and $D_c(6)=13/3, 14/3, 5$.

---

## 5. Theorem 4 — Exact $SU(N_c)$ Color-Algebra Engine (`scripts/prove_theorem_4.py`)

We implement an exact treewidth-greedy $SU(N_c)$ Fierz contraction engine for $\prod_v \tilde f^{abc}$ with $\tilde f^{abc} = \mathrm{Tr}([T^a, T^b]T^c)$ and $\mathrm{Tr}(T^a T^b) = \delta^{ab}$ (dropping length-1 traces since $\mathrm{Tr}(T^a)=0$), and verify it numerically against explicit $SU(2)$ and $SU(3)$ generator matrices (`maxerr` $2.84\times 10^{-14}$ for $SU(2)$, $2.13\times 10^{-14}$ for $SU(3)$). It reproduces the exact color factors of `t12`, the 1-loop box, the 2-loop planar/nonplanar double-boxes $P_2, NP_2$, and the 3-loop planar ladder $P_3$, verifying the exact leading double-trace ladder sequence $2^{L+1}-2 = (2, 6, 14)$ for $L=1,2,3$.

*(Archival Slurm scripts `64171859` `enum6.py` and `64171994` `sym5_fullcolor.py` + `bb2026_genus1_audit.py` exited with `RC=1` after queue packing onto `64172399`; see `log.md`. No results from those archival scripts are claimed here, and this self-contained package does not redistribute third-party `.m` or `.txt` files.)*

---

## 6. Theorem 5 — Pure Graph-Counting Joint $S_{6\to 5}^{\mathrm{cubic}} + S_{6\to 4}^{\mathrm{cubic}}$ Farkas No-Go Theorems & Two-Block Restoration on Undotted Simple Graphs (`scripts/prove_theorem_5.py`)

**Scope (pure graph-counting statement on undotted simple graphs only):** The results below operate exclusively on the **undotted simple-graph strata** (`C10_0..5` at $V=10, E=15$; `V9_0..2` at $V=9, E=14$; `V8_0..1` at $V=8, E=13$ — omitting dotted $d_{\mathrm{num}}=1,2$ sectors at $V \le 8, V \le 9$). Moreover, $S_{6\to 5}^{\mathrm{cubic}}$ and $S_{6\to 4}^{\mathrm{cubic}}$ ignore propagator dots created by deletion, retain *all* $\binom{E}{2}$ two-edge deletions (rather than only deletions of the most-dotted propagators), and perform no IBP reduction. By contrast, Bern et al. (2018) Sec. VII keeps only deletions of the most-dotted propagators and states that cross-loop consistency holds after IBP reduction. We therefore present Theorem 5 strictly as a **graph-counting theorem** on these undotted simple-graph strata; we do **not** prove or claim that these projections give necessary conditions for patterns (i)/(ii) of the physical amplitude.

Evaluating all $\binom{E}{2}$ two-edge deletions (with degree-2 smoothing) onto the two simple 4-loop cubic topologies $\{\mathrm{prism}, K_{3,3}\}$ — whose reference ratio is $(1/4 + 1/2) : 1/4 = 3 : 1$ — produces exact differences $p_G - 3 k_G$:

- **Undotted $C_{10}$ ($V=10, E=15, 0\text{ dots}$, $d_{\mathrm{num}}=2$):** $p_G - 3 k_G = [0, 50, 7, 10, 0, 15] \ge 0$ for *all six* graphs, vanishing only on $\{C_{10,0}, C_{10,4}\}$. Hence **no** non-negative linear combination $\sum c_i G_i$ ($c_i \ge 0$) can simultaneously match both the graph-counting projections $S_{6\to 5}^{\mathrm{cubic}} \propto Q_3/48 + M_8/16$ and $S_{6\to 4}^{\mathrm{cubic}} \propto 3\,\mathrm{prism} + K_{3,3}$ (since $C_{10,4}$ has $N_{\mathrm{add}}$ difference $6 - 16 = -10$, forcing $c_4=0$, leaving only $C_{10,0}$ with $N_{\mathrm{add}}=(0,0)$). Furthermore, across all $3^6 = 729$ signed vectors $\sigma \in \{-1,0,+1\}^6$, **0** satisfy both graph-counting conditions simultaneously.
- **Undotted $V_9$ ($V=9, E=14, 0\text{ dots}$, $d_{\mathrm{num}}=1$):** $p_G - 3 k_G = [-4, -1, -2] < 0$ strictly for *all three* graphs. Hence **no** non-negative linear combination hits $\mathrm{prism}:K_{3,3} = 3:1$ under $S_{6\to 4}^{\mathrm{cubic}}$.
- **Undotted $V_8$ ($V=8, E=13, 0\text{ dots}$, $d_{\mathrm{num}}=0$):** $p_G - 3 k_G = [-3, -4] < 0$ strictly for *both* graphs.
- **Mixed undotted $C_{10} + V_9$ unit-symmetry-factor sums:** Across all $3^9 = 19,683$ sign vectors $\sigma \in \{-1,0,+1\}^9$ (allowing either relative sign between $6\to 5$ and $6\to 4$), **0** satisfy both graph-counting conditions simultaneously.
- **Two-block positive restoration:** Allowing a single positive relative weight $\alpha$ between the undotted $d_{\mathrm{num}}=2$ cubic block and the undotted $d_{\mathrm{num}}=1$ block $(V_{9,1}/2 + V_{9,2}/8)$ ($\Delta_{V_9} = -3/4$) restores exact simultaneous balance for all three pure-positive $C_{10}$ subsets: $\alpha = 3$ for $\{C_{10,2}, C_{10,3}\}$, $\alpha = 7/2$ for $\{C_{10,1}, C_{10,4}, C_{10,5}\}$, and $\alpha = 13/2$ for $\{C_{10,1..5}\}$.
- **2-dot orbit bijection:** Every one of the $3 + 6 = 9$ non-adjacent 2-dot orbits on $Q_3$ and $M_8$ arises from a *unique* graph in $\{C_{10,1..5}\}$.

This does **not** enumerate dotted $d_{\mathrm{num}}=1,2$ sectors and does **not** refute PC-1686 for the full numerator-dressed, IBP-reduced six-loop $\mathcal{N}=8$ supergravity amplitude.

---

## 7. Dynamic Primary-Source Audit (`scripts/audit_literature.py`)

All `12` `checked_by_calculation` entries evaluate dynamically with zero hardcoded verification booleans (`4` programmatically flagged: `AUD-05` `1210.7709` sum `+48` vs `1804.09311` sum `-84` after IBP/normalization, `AUD-06` $L=5$ critical-dimension split `24/5` vs `26/5`, `AUD-07` subleading weight sum `24` at $L=2$ vs `48` at $L=3..5$, and `AUD-12` Eq. (7.15) IBP weight shift `3/4` vs `6/5`), plus `16` `manual_reading_only` entries. Unflagged checks match `1804.09311` Eq. (6.11) (`-17.8804` vs `-17.9`), `1207.6666v2` Eq. (6) (`45.0272` vs `45.0`), `1008.3327` (`36\zeta_3 = 43.27405` vs `43.274`), exact $L=2$ ratio `20`, and `2511.21807v3` Table I, Eq. (24) (`427.40556` vs `427.406`, visually confirming denominator `/4` on PNG p. 5), and Appendix A (`-69.9926` vs `-69.993`, `36.6401` vs `36.64`).
