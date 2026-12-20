# Improved Unconditional Exponents for the Goldbach and Shifted-Prime Jacobsthal Functions

**Author:** Leonardo Arzeno ([ORCID: 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Version:** `v2.1.0` (December 20, 2026)  
**Preprint:** [`paper/jacobsthal_exponents.pdf`](paper/jacobsthal_exponents.pdf) (19 pages; LaTeX source [`paper/jacobsthal_exponents.tex`](paper/jacobsthal_exponents.tex))  
**MSC 2020:** Primary 11N36; Secondary 11N35, 11P32, 11A07

**Zenodo:** all versions [10.5281/zenodo.25442554](https://doi.org/10.5281/zenodo.25442554) · version `v2.1.0` [10.5281/zenodo.25453190](https://doi.org/10.5281/zenodo.25453190) ([record](https://zenodo.org/records/25453190)) · version `v2.0.0` [10.5281/zenodo.25445383](https://doi.org/10.5281/zenodo.25445383) ([record](https://zenodo.org/records/25445383)) · version `v1.0.0` [10.5281/zenodo.25442555](https://doi.org/10.5281/zenodo.25442555) ([record](https://zenodo.org/records/25442555)).

| Zenodo file | Size (bytes) | md5 | Version |
| --- | --- | --- | --- |
| `jacobsthal_exponents.pdf` | 631332 | `53fc0c9a3b6159e3820aa7665dcba6a7` | `v2.1.0` |
| `jacobsthal_exponents.tex` | 88395 | `7b4ec8eba5c59d78e8394207712f44ec` | `v2.1.0` |
| `jacobsthal_exponents_v2.1.0.zip` | 606311 | `4363abb7347b905691dd2be4332d1571` | `v2.1.0` (`git archive` of `04d8ff2`) |
| `jacobsthal_exponents.pdf` | 627171 | `40ff1ec9a6d5c618cd81279dea28a6cc` | `v2.0.0` |
| `jacobsthal_exponents.tex` | 87271 | `1d53dfad9ff19f5b913d8ee0b984d271` | `v2.0.0` |
| `jacobsthal_exponents_v2.0.0.zip` | 598341 | `4351f291e851439315d987e3e9eb1935` | `v2.0.0` (`git archive` of [`e1c7517`](https://github.com/LeonardoArzeno/jacobsthal-sieve-exponents/tree/e1c7517)) |
| `jacobsthal_exponents.pdf` | 535660 | `c2c22fce5b348b83296b3d99ea865e21` | `v1.0.0` |
| `jacobsthal_exponents.tex` | 71766 | `5b58d9df58abefa559af17560b0e2bfa` | `v1.0.0` |
| `jacobsthal_exponents_v1.0.0.zip` | 506646 | `e0013dd8085de0fba44fe2aee808b2f0` | `v1.0.0` (`git archive` of [`cb64abf`](https://github.com/LeonardoArzeno/jacobsthal-sieve-exponents/tree/cb64abf)) |

## Overview

This repository accompanies the preprint *"Improved Unconditional Exponents for the Goldbach and Shifted-Prime Jacobsthal Functions"*, improving the unconditional upper bound $J(k) \ll_\varepsilon k^{4+\varepsilon}$ of Salazar (`arXiv:2611.10059`, November 2026) for the restricted Goldbach Jacobsthal function $J(k)$ down to $k^{3.07}$, and breaking exponent $3$ unconditionally for the parallel fixed-shift function $J^{(2h)}(k) \ll_h k^{2.97}$.

### Main results (`v2.0.0`)

1. **Unified rough-set switching on $\mathcal{M}^*(\varpi) := \{2 \le n \le N : P^-(n) \ge N^\varpi\}$ (Theorem 1.1):** Partitioning $\mathcal{M}^*(\varpi)$ disjointly into primes and Type II composite slices $\mathcal{M}_\sigma = \{p_1 m \le N : p_1 \sim N^\sigma,\, P^-(m) \ge p_1\}$ ($\sigma \in [\varpi, 1/2]$) raises the sifted mass to $\omega(1/\varpi)/\varpi$ with zero extra logarithmic loss while controlling all slices under a single Chen–Iwaniec switching upper bound $S(\mathcal{B}, z_*)$ ($z_* < N^{u_{\mathrm{sw}}} < N^\varpi$):
   - **Pure Bombieri–Vinogradov bound (Theorem 1.1(a)):** From $\vartheta = 1/2$ alone (zero Kloostermania, via a one-line Buchstab inequality at $\varpi_{\mathrm{BV}} = 0.2820$, certified margin $+0.041171$), unconditionally $J(k) \ll k^{3.55}$ and $J^{(2h)}(k) \ll_h k^{3.55}$.
   - **Goldbach (Theorem 1.1(b)):** Combining Lichtman's Proposition 5.2 at $Q_3 = 1$ on $\mathcal{M}_\sigma$ with three-step Buchstab on primes (Lichtman Prop. 6.6 + degenerate-case Lemma 4.3) and switching $C_{\mathrm{sw}}^{\mathrm{GB}} \le 3.4421$ certifies $\varpi_{\mathrm{GB}}^* = 0.3260$ (margin $+0.034617$), giving unconditionally
     $$J(k) \;\ll\; k^{3.07}$$
     (with no $\varepsilon$-loss), improving Salazar's $k^{4+\varepsilon}$ by $0.93$.
   - **Fixed shift — breaking exponent $3$ (Theorem 1.1(c)):** Combining Pascadi's Proposition 4.4 at $Q_3 = 1$ on $\mathcal{M}_\sigma$ with three-step Buchstab on primes (Pascadi Thm. 5.4) and switching $C_{\mathrm{sw}} = 10/3$ certifies $\varpi_{\mathrm{tw}}^* = 0.3370 > 1/3$ (margin $+0.039370$), giving unconditionally
     $$J^{(2h)}(k) \;\ll_h\; k^{2.97} \;<\; k^3$$
     for every fixed $h \in \mathbb{N}$ (with no $\varepsilon$-loss). Because $3 \times 0.3370 = 1.011 > 1$, every surviving pair $(n, n+2h)$ simultaneously satisfies $n \in P_2$, $n + 2h \in P_2$, and $P^-(n(n+2h)) > N^{0.3370}$ (with $\gg_h N/(\log N)^2$ pairs).

2. **Computer-free $Q_3 = 1$ semiprime bounds (Theorem 1.2):** Sifting a single semiprime slice $m = p_1 p_2$ at the exact peaks $\sigma_{\mathrm{GB}} = 103/256$ (Lichtman Prop. 5.2) and $\sigma_{\mathrm{tw}} = 3/8$ (Pascadi Prop. 4.4) collapses the third modulus factor to $Q_3 = 1$ for ordinary double well-factorable Iwaniec weights, yielding purely analytic bounds $J(k) \ll k^{3.35}$ ($\varpi < 153/512$) and $J^{(2h)}(k) \ll_h k^{3.201}$ ($\varpi < 5/16$).

3. **Rough shifted primes and factorability-free 3D prime volumes (Theorems 1.3 and 1.4):** Restricting to prime representations gives $P^-(N-p) > N^{0.2810}$ ($J(k) \ll k^{3.56}$) and $P^-(p+2h) > N^{0.3031}$ ($J^{(2h)}(k) \ll_h k^{3.30}$). Using only absolute-value triple-convolution equidistribution (Pascadi Prop. 6.3) at $(146/317, 171/634, 171/634)$ gives $J^{(2h)}(k) \ll_h k^{3.708}$ with no well-factorable weights.

4. **Half-dimensional collapse and structural barriers (Proposition 1.5 and Section 7):** Restricting supports to primes $q \equiv 3 \pmod 4$, the half-dimensional sieve with Bombieri–Vinogradov alone gives $J_{3\bmod 4}^{(2)}(k) \ll k(\log k)^{3/2}$. Section 7 also records the prime-only Bombieri–Vinogradov barrier, the Elliott–Halberstam parity ceiling at exponent $2$, and the limitation of pointwise additive fractional weights.

> **Scope and transparency:** This work establishes unconditional sieve-theoretic exponents for $J(k)$ and $J^{(2h)}(k)$ and makes no claim toward the Goldbach or Twin Prime Conjectures. The proofs, numerical certification scripts, and manuscript text were developed with AI assistance and have not yet undergone independent human refereeing.

## Reproducible Verification Scripts (`scripts/`)

| File | Description |
| --- | --- |
| [`scripts/certify_rough_union.py`](scripts/certify_rough_union.py) | Standalone continuum box-bound certifier for Theorem 1.1 (a), (b), (c) ($\mathcal{M}^*(\varpi)$), including exact finite-$N$ sanity check, monotone Buchstab $\omega(t)$ brackets, 3-step prime lower bounds, and composite/switching integrals |
| [`scripts/certify_rough_union_output.txt`](scripts/certify_rough_union_output.txt) | Exact recorded UTF-8 output of `certify_rough_union.py` |
| [`scripts/verify_semiprime_q3_eq_1.py`](scripts/verify_semiprime_q3_eq_1.py) | Exact rational (`fractions.Fraction`) verification of Theorem 1.2 ($Q_3 = 1$ semiprimes) and continuum Lemma 3.1 across $\sigma \in [0.30, 0.495]$ |
| [`scripts/verify_semiprime_q3_eq_1_output.txt`](scripts/verify_semiprime_q3_eq_1_output.txt) | Exact recorded UTF-8 output of `verify_semiprime_q3_eq_1.py` |
| [`scripts/certify_all_exponents.py`](scripts/certify_all_exponents.py) | Standalone continuum box-bound certifier for Theorem 1.3 (rough shifted primes) and exact rational verifier for Theorem 1.4 (3D prime volume) |
| [`scripts/certify_all_exponents_output.txt`](scripts/certify_all_exponents_output.txt) | Exact recorded UTF-8 output of `certify_all_exponents.py` |
| [`scripts/verify_primorial_j2.py`](scripts/verify_primorial_j2.py) | Exact computation of primorial-wheel $j_1(P_r)$ and $j_2(P_r)$ for $r=1\dots 8$ ($P_8 = 9{,}699{,}690$, `v2.1.0`) |
| [`scripts/verify_primorial_j2_output.txt`](scripts/verify_primorial_j2_output.txt) | Exact recorded UTF-8 output of `verify_primorial_j2.py` |
| [`lean/JacobsthalMirror2D.lean`](lean/JacobsthalMirror2D.lean) | Lean 4 verification (`EXIT: 0`, zero `sorry`) of the 2D primorial-wheel mirror criterion `jacobsthal2D_mirror_implies_twin` (`v2.1.0`) |

### Running all verifiers

```bash
cd scripts
python verify_semiprime_q3_eq_1.py
python certify_rough_union.py
python certify_all_exponents.py
```

### Rebuilding the PDF

```bash
cd paper
pdflatex -interaction=nonstopmode jacobsthal_exponents.tex
pdflatex -interaction=nonstopmode jacobsthal_exponents.tex
pdflatex -interaction=nonstopmode jacobsthal_exponents.tex
```

## License

Manuscript files under `paper/` are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Scripts under `scripts/` are licensed under the MIT License (see [`LICENSE`](LICENSE)).
