# Improved Unconditional Exponents for the Goldbach and Shifted-Prime Jacobsthal Functions

**Author:** Leonardo Arzeno ([ORCID: 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Version:** `v1.0.0` (December 20, 2026)  
**Preprint:** [`paper/jacobsthal_exponents.pdf`](paper/jacobsthal_exponents.pdf) (16 pages; LaTeX source [`paper/jacobsthal_exponents.tex`](paper/jacobsthal_exponents.tex))  
**MSC 2020:** Primary 11N36; Secondary 11N35, 11P32, 11A07

**Zenodo:** all versions [10.5281/zenodo.25442554](https://doi.org/10.5281/zenodo.25442554) · version `v1.0.0` [10.5281/zenodo.25442555](https://doi.org/10.5281/zenodo.25442555) ([record](https://zenodo.org/records/25442555)).

| Zenodo file | Size (bytes) | md5 | Version |
| --- | --- | --- | --- |
| `jacobsthal_exponents.pdf` | 535660 | `c2c22fce5b348b83296b3d99ea865e21` | `v1.0.0` |
| `jacobsthal_exponents.tex` | 71766 | `5b58d9df58abefa559af17560b0e2bfa` | `v1.0.0` |
| `jacobsthal_exponents_v1.0.0.zip` | 506646 | `e0013dd8085de0fba44fe2aee808b2f0` | `v1.0.0` (`git archive` of [`cb64abf`](https://github.com/LeonardoArzeno/jacobsthal-sieve-exponents/tree/cb64abf)) |

## Overview

This repository accompanies the preprint *"Improved Unconditional Exponents for the Goldbach and Shifted-Prime Jacobsthal Functions"*, improving the unconditional upper bound $J(k) \ll_\varepsilon k^{4+\varepsilon}$ of Salazar (`arXiv:2611.10059`, November 2026) for the restricted Goldbach Jacobsthal function $J(k)$, and establishing sharper exponents for the parallel fixed-shift function $J^{(2h)}(k)$ both with well-factorable linear-sieve weights and with factorability-free absolute-value triple-convolution estimates.

### Main results

All numerical constants and integral inequalities are verified using continuum box bounds evaluated in IEEE-754 `float64` with explicit conservative relative safety factors $(1 \pm 10^{-11})$ (plus exact rational arithmetic for Theorem 1.3) by [`scripts/certify_all_exponents.py`](scripts/certify_all_exponents.py):

1. **Goldbach Jacobsthal exponent (Theorem 1.1):** For every sufficiently large even integer $N$, there are at least $0.004\,\Pi_N(N)$ primes $N^{0.2810} < p < N$ with $P^-(N-p) > N^{0.2810}$. Consequently, Salazar's Goldbach Jacobsthal function satisfies unconditionally
   $$J(k) \;\ll\; k^{3.56}$$
   (with no $\varepsilon$-loss, since $1/0.2810 = 3.5587\ldots < 3.56$), improving $k^{4+\varepsilon}$ by more than $0.44$. The proof combines a three-step Buchstab decomposition strictly inside $\mathcal{D}^-(D)$ with Lichtman's Goldbach-uniform equidistribution estimates (`arXiv:2309.08522`, Propositions 5.2, 6.1, and 6.6, together with a self-contained verification of the degenerate factorization case $D/(Ab) < 1$ for $\alpha = 1$) and Chen–Iwaniec switching ($C_{\mathrm{sw}}^{\mathrm{GB}} \le 3.4421$).

2. **Fixed-shift Jacobsthal exponent (Theorem 1.2):** For any fixed positive integer $h \in \mathbb{N}$ and sufficiently large $N$, there are at least $0.003\,\Pi_{2h}(N)$ primes $N^{0.3031} < p \le N$ with $P^-(p+2h) > N^{0.3031}$. Consequently,
   $$J^{(2h)}(k) \;\ll_h\; k^{3.30}$$
   (with no $\varepsilon$-loss, since $1/0.3031 = 3.2992\ldots < 3.30$), combining three-step Buchstab strictly inside $\mathcal{D}^-(D)$ with Pascadi's Theorem 5.4 (verbatim, using only the Bombieri–Vinogradov floor $1/2$) and Propositions 4.4 and 5.2 (`arXiv:2505.00653v2`, switching constant $10/3$).

3. **Factorability-free 3D prime-volume bound (Theorem 1.3):** Using only absolute-value equidistribution (no well-factorable sieve weights), optimizing Pascadi's triple-convolution constraints (`arXiv:2505.00653v2`, Proposition 6.3) yields the exact rational extremizer $(a^*, b^*, c^*) = (146/317,\, 171/634,\, 171/634)$ at level $\rho^* = 171/317 \approx 0.53943$. Eliminating non-principal characters via Siegel–Walfisz and the multiplicative large sieve gives $\gg_h N/(\log N)^4$ integers $m = p_1 p_2 p_3 \le N$ with $P^-(m(m+2h)) > N^{0.26969}$, hence unconditionally
   $$J^{(2h)}(k) \;\ll_h\; k^{3.708}.$$

4. **Structural boundaries (Section 6):** Records why the classical Bombieri–Vinogradov theorem alone cannot improve Salazar's $k^{4+\varepsilon}$ within this linear-sieve framework even with Chen–Iwaniec switching, discusses arbitrary-shift two-residue covers $j_2(P_r)$ (DHR sifting limit $\beta_2 = 4.26645\ldots$) and a heuristic $\sqrt{\log Q}$ scaling obstacle to BBMST distortion on dyadic blocks, and notes why even full Elliott–Halberstam saturates at the parity ceiling $k^{2+\varepsilon}$ strictly above Salazar's threshold $(1-\eta)(k\log k)^2$.

> **Scope and transparency:** This work establishes unconditional sieve-theoretic exponents for $J(k)$ and $J^{(2h)}(k)$ and makes no claim toward the Goldbach or Twin Prime Conjectures. The proofs, numerical certification script, and manuscript text were developed with AI assistance and have not yet undergone independent human refereeing.

## Reproducible Continuum Certification (`scripts/`)

| File | Description |
| --- | --- |
| [`scripts/certify_all_exponents.py`](scripts/certify_all_exponents.py) | Standalone Python 3.10+ (`numpy`) verifier (~2 minutes runtime) computing continuum box bounds in `float64` with explicit $(1 \pm 10^{-11})$ safety factors, strict $\mathcal{D}^-(D)$ support checks, exact rational verification for Theorem 1.3, and all rows of Tables 1–2 |
| [`scripts/certify_all_exponents_output.txt`](scripts/certify_all_exponents_output.txt) | Exact recorded certification ledger output |

### Running the certification script

```bash
cd scripts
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
