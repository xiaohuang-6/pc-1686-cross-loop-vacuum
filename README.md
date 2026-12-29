# PC-1686 — Partial Result: All-$L$ Orbit-Stabilizer Theorem, Six-Loop $\mathcal{N}=8$ Supergravity Numerator Census & Farkas No-Go Theorems, Exact $M_8$ Baikov Reduction, and Subleading-Color $\mathcal{N}=4$ sYM Audit

This repository contains the reproducible verification package for our **partial result** on OpenRSI Physics Commons problem **`PC-1686`** (*Cross-loop relations among vacuum integrals for leading ultraviolet divergences*).

## Earlier work credited

This work explicitly builds on accepted community submission **`#6208`** (`PCR-6208`, Xinyi Bai, 24 Dec 2026), which analyzed planar (leading-color) $\mathcal{N}=4$ sYM for $L \ge 7$ via $f$-graphs (assuming $D$-dimensional uplift, $K_4$-freeness, and the triangle rule), showed basis dependence of (i) and basis-class failure of (ii) at $L=7$, and counted 7 bridgeless scalar weighted-girth-$\ge 4$ graphs at 6-loop $\mathcal{N}=8$ SUGRA ($D_c=13/3$) noting none contains $M_8$. We do **not** repeat those planar $L \ge 7$ derivations; instead we address the three areas explicitly left open by `#6208` and the `PC-1686` card:

1. **All-loop structural theory (Theorem 1):** Exact Orbit-Stabilizer cross-loop identity and universal cubic girth-$\ge 4$ sum rule $\lambda_L = \binom{3L-6}{2} - 6(L-2) = \frac{3}{2}(L-2)(3L-11)$ ($\lambda_6 = 42$), plus exact $L=2$, $D=7$ sunset poles $V(3,3,1) = \pi/10$, $V(3,2,2) = \pi/15$ (exact subleading/leading ratio $20/N_c^2$).
2. **Six-loop $\mathcal{N}=8$ supergravity beyond scalar graphs (Theorems 2 & 5):** Complete exact enumeration (independent Python + zero-warning ISO C++17) of all connected bridgeless weighted-girth-$\ge 4$ graphs at $D_c=13/3$ across $d_{\mathrm{num}}=0$ ($7$ scalar graphs: $3+2+2$ at $V=6,7,8$; $1$ contains $Q_3$, $0$ contain $M_8$), $d_{\mathrm{num}}=1$ ($3$ graphs at $V=9,E=14$), and $d_{\mathrm{num}}=2$ ($6$ cubic graphs at $V=10,E=15$, all 3-edge-connected), exact $S_{6\to 5}^{\mathrm{cubic}}$ sign-vector classification (`42` nonzero, `8` full $\pm 1$, `3` pure-positive $\{0,1\}$ up to `C10_0`), exact 9-orbit 2-dot bijection onto $Q_3$ and $M_8$, and exact joint $S_{6\to 5}^{\mathrm{cubic}} + S_{6\to 4}^{\mathrm{cubic}}$ Farkas no-go theorems (`0` solutions across all `729` pure-$C_{10}$ and all `19,683` mixed $C_{10}+V_9$ sign vectors in $\{-1,0,+1\}$; strictly restored at two-block level with $\alpha = 3, 7/2, 13/2$).
3. **Exact Baikov maximal-cut structure at $D_c=24/5$ (Theorem 3):** Exact factorization of the 5-loop $\mathcal{N}=8$ SUGRA master Baikov polynomials $B_{M_8}(y_1,y_2,y_3) = -2 y_1 y_2 y_3 (y_1 - y_2)(y_2 - y_3)$ and $B_{Q_3}(y_1,y_2,y_3) = -2 y_2 y_3 (y_1 - y_2)(y_1 y_2 - y_1 y_3 - y_2^2)$, yielding an exact closed-form Beta-function chamber integral $\mathcal{I}_{M_8}^{\mathrm{MC}}(24/5) = 2^{-3/5} B(2/5,2/5) B(1/5,2/5) = 19.066167527\ldots$ (checked to $1.59\times 10^{-39}$ by smooth-substituted 40-dps `mpmath.quad`) and explicit $D$-rational single-dot residue coefficients ($(D-5)/2 = -1/10$ on rung $e_8$, $-2(D-5)^2/(3D-16) = +1/20$ on rim $e_0$ at $D=24/5$).
4. **Exact $SU(N_c)$ color algebra & dynamic primary-source audit (Theorem 4 & `audit_literature.py`):** Exact Fierz contraction engine verified numerically against explicit $SU(2)$ and $SU(3)$ generator matrices to $< 3\times 10^{-14}$ (proving exact ladder double-trace sequence $2^{L+1}-2 = 2, 6, 14$), plus a 12-item dynamic `checked_by_calculation` audit (`4` programmatically flagged, zero hardcoded booleans) spanning `arXiv:1804.09311v1`, `1207.6666v2`, `1210.7709v1`, `1008.3327`, and **Bargheer & Bekov (2026)**, *Phys. Rev. D* **114**, 045008 (`arXiv:2511.21807v3`, 22 Sep 2026).

## Honest scope

This is strictly a **partial result**. The full six-loop $\mathcal{N}=8$ supergravity integrand (with complete IBP reduction of all dot/triangle/numerator sectors in $D_c(6)$ and proof of its exact critical dimension), six-loop subleading-color $\mathcal{N}=4$ sYM, and an all-loop derivation or counterexample for arbitrary integral bases remain **open**. No third-party PDFs, `.tex` sources, or `.m` ancillary files are redistributed in this repository.

## Reproducing

```bash
./verify.sh
```

`verify.sh` checks optimized-Python refusal (`-O` and `PYTHONOPTIMIZE=1` exit `2`), runs all five theorem scripts and the dynamic literature audit, compiles and runs `cpp/cross_check.cpp` with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, verifies Python–C++17 agreement, runs `34` adversarial tamper tests, validates `manifest.json` SHA-256 digests, and checks repository hygiene (`PYC_COUNT=0`, `PDF_TEX_M_COUNT=0`, `LEAK_HITS=0`).
