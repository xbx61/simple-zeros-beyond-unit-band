# Simple zeros on the critical line beyond the unit band

*A bounded inertia count, a common contraction and a four-variable divisor calculation*

**Yi Liu** · [shanghaiafei61@gmail.com](mailto:shanghaiafei61@gmail.com) · [ORCID: 0009-0009-7249-8489](https://orcid.org/0009-0009-7249-8489)  
Preprint · December 2026 · Release `v1.0.0` · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25219262.svg)](https://doi.org/10.5281/zenodo.25219262)

[Zenodo Preprint (DOI)](https://doi.org/10.5281/zenodo.25219262) · [Preprint PDF (17 pp.)](release/simple_zeros_beyond_unit_band.pdf) · [LaTeX source](release/simple_zeros_beyond_unit_band.tex) · [Markdown](release/simple_zeros_beyond_unit_band.md) · [1-second verifier](release/verify.py) · [SHA256SUMS](release/SHA256SUMS)

---

## Overview

For nontrivial zeros of the Riemann zeta function with positive imaginary part up to height $T$, let $N(T)$ count all nontrivial zeros with multiplicity and let $N_s(T)$ count those lying on the critical line $\Re s = 1/2$ with multiplicity **one**. Put $\kappa_s = \liminf_{T \to \infty} N_s(T)/N(T)$.

This repository contains the complete 17-page preprint and an exact, zero-dependency Python verifier establishing two **unconditional** lower bounds for $\kappa_s$. Neither bound assumes the Riemann Hypothesis, the GUE conjecture, or a prime-pair conjecture.

| Result | Maximum mollifier length | Exact certified rational lower endpoint | Decimal lower bound | Moment input |
| --- | --- | --- | --- | --- |
| **Theorem A** | ≤ T<sup>0.499</sup> | `336510186426398389403664213710102591 / 500000000000000000000000000000000000` | > 67.302037% (`0.673020372852...`) | Functional equation and separated frequencies (no long-mollifier dispersion theorem) |
| **Theorem B** | ≤ T<sup>0.570</sup> | `84235295969786888843313015946892319 / 125000000000000000000000000000000000` | > 67.388236% (`0.673882367758...`) | Pratt–Robles ([arXiv:1706.04593v3](https://arxiv.org/abs/1706.04593v3), Theorem 1.2, last case; *Res. Number Theory* **4**, Art. 9, 2018) |

On the same unconditional numerator and denominator convention ($N_s(T)/N(T)$ without assuming RH), Knausgård ([arXiv:2610.08965](https://arxiv.org/abs/2610.08965), Theorem 1.3) gives $1669159/2478195 = 0.67353820018\ldots$; Theorem B improves this unconditionally by more than $0.000344167576$. *(This work is strictly unconditional and is distinct from RH-conditional or RH-replayed formalizations.)*

---

## Method in Brief

1. **Bounded-inertia self-adjoint zero count (§2)**: Forms a trace-class self-adjoint operator $A$ over all complex ordinates (pairing off-line mirror zeros), proves $\operatorname{Tr} k(A) \le 2N + s_J + o(N)$, removes two opposite corner squares beyond the unit band $[-1,1]$ at a bounded singular-value cost $\mathcal{C}(X)$, and evaluates the complement inside $[-1,1]$.
2. **Smooth-cutoff Dirichlet approximation and frequency measures (§3)**: Uses $D_0(s) = \sum_{j\ge 1} \eta_0(j/T^2) j^{-s}$ with $\eta_0 \in C_c^\infty([0,\infty))$ and establishes arbitrary power saving $\partial_t^r(D_0 - \zeta) = O_{B,r}(T^{-B})$ via Poisson summation and meromorphic continuation of the zero-mode integral, yielding the limiting frequency measures.
3. **Weighted-gauge factorization and shared contraction inequality (§4)**: Factors the removed corner operator through one weighted common contraction tested simultaneously across products, isolating the actual diagonal and extracting two distinct lower bounds from the same data.
4. **Equal-ratio grouping and four-variable divisor measure (§5)**: Removes the diagonal before grouping equal ratios in the short divisor factor, reducing the off-band cost to explicit four-variable divisor integrals with atomic mass at the inner join.
5. **Exact finite rational certificate (§6)**: Evaluates every finite integral and budget inequality in exact integer and rational arithmetic (`fractions.Fraction`, zero floating-point operations). An independent Appendix proves two signed pairings for the short divisor factor that do not enter Theorems A or B.

---

## One-Second Reproduction (Standard Library Only)

The `release/` directory contains the unmodified frozen verification bundle (archived as `Release 82.1` in `release/SHA256SUMS`), isolated from Git metadata and top-level repository files so `verify.py` validates every file strictly across Linux, macOS, and Windows (`.gitattributes` freezes exact bytes inside `release/`).

With Python 3.9 or later and assertions enabled:

```bash
git clone https://github.com/xbx61/simple-zeros-beyond-unit-band.git
cd simple-zeros-beyond-unit-band/release
python3 verify.py
```

`verify.py` uses **only the Python standard library**, runs in roughly **one second**, and exits with code `0` after checking:

- SHA-256 digests of all 9 files in `release/SHA256SUMS` and absence of extra files in `release/`;
- AST inspection of `verify.py` and `cert_geo815g.py` confirming zero floating-point or complex literals;
- Exact integer/rational reproduction of `exact.log`, all 38 printed table entries, and both exact endpoint fractions;
- Independent bounds from the rounded table, the coefficient identity through $4096$, and auxiliary rational checks.

### Optional Numerical Cross-Check

With NumPy installed, run the independent 24- and 48-point Gauss–Legendre quadrature diagnostic inside `release/` (floating-point arithmetic plays no role in the proof):

```bash
python3 crosscheck.py
```

---

## Analytic Scope and Verification Boundary

- **Machine-checked by `verify.py`**: All finite integer and rational inequalities in Section 6, the 38 table values, the exact rational lower endpoints, and the file integrity manifest.
- **Human-readable analytic proof**: Sections 2–5 and the Appendix are classical analytic arguments. They have **not** yet undergone external journal peer review and have **not** been formalized in Lean 4. Independent evaluation of the height limits, operator inequalities, and invocation of Pratt–Robles Theorem 1.2 requires reading the preprint.

---

## Repository Layout and Canonical File Digests

```text
simple-zeros-beyond-unit-band/
├── README.md                              # Overview, reproduction steps, scope, citation
├── LICENSE                                # MIT (code) + CC BY 4.0 (manuscript)
├── CITATION.cff                           # Machine-readable citation metadata (DOI + ORCID)
├── .gitattributes                         # Preserves exact bytes in release/ across all OS
└── release/                               # Unmodified frozen verification bundle (Release 82.1)
    ├── simple_zeros_beyond_unit_band.pdf  # Canonical 17-page preprint PDF
    ├── simple_zeros_beyond_unit_band.tex  # Self-contained AMS-LaTeX source
    ├── simple_zeros_beyond_unit_band.md   # Markdown source
    ├── cert_geo815g.py                    # Exact integer/rational certificate (stdlib only)
    ├── verify.py                          # Master offline verifier (stdlib only)
    ├── crosscheck.py                      # Optional NumPy Gauss quadrature check
    ├── exact.log                          # Deterministic rational reference output
    ├── crosscheck.log                     # Reference numerical diagnostic output
    ├── README.md                          # Release-level verification notes
    └── SHA256SUMS                         # Checksum manifest for the 9 release files
```

- **Permanent Zenodo Preprint DOI**: [10.5281/zenodo.25219262](https://doi.org/10.5281/zenodo.25219262) (all-versions Concept DOI: `10.5281/zenodo.25219261`)
- **Canonical 17-page PDF** (`release/simple_zeros_beyond_unit_band.pdf`) SHA-256:
  ```text
  8f9b434cc4ab0eb4d8880c31a52243378581eb3176d8dc25b6245f348965bf54
  ```
- **Packaged release archive** (`simple_zeros_beyond_unit_band_v1.0.0.zip`, attached to GitHub Release `v1.0.0` and Zenodo) SHA-256:
  ```text
  2bc26b4ffc44ced5aa756125ed1d80a26a6b7fe026e82a5dc3cdf3654de40922
  ```

---

## License

- **Code & verification scripts** (`release/*.py`): [MIT License](LICENSE).
- **Preprint manuscript** (`release/simple_zeros_beyond_unit_band.{pdf,tex,md}`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

---

## Citation

Machine-readable metadata is provided in [CITATION.cff](CITATION.cff).

```bibtex
@misc{liu2026simplezeros,
  author       = {Yi Liu},
  title        = {Simple zeros on the critical line beyond the unit band},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25219262},
  url          = {https://doi.org/10.5281/zenodo.25219262},
  note         = {Preprint and exact rational verification archive; GitHub repository: https://github.com/xbx61/simple-zeros-beyond-unit-band}
}
```
