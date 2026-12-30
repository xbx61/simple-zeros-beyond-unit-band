# More than 67.388236% of the Nontrivial Zeros of the Riemann Zeta Function Are Simple and Lie on the Critical Line

*An Unconditional Bound via Spectral Analysis Beyond the Unit Band (A bounded inertia count, a common contraction and a four-variable divisor calculation)*

**Yi Liu** · [ORCID: 0009-0009-7249-8489](https://orcid.org/0009-0009-7249-8489) · [shanghaiafei61@gmail.com](mailto:shanghaiafei61@gmail.com)  
Unconditional Preprint · **Version `v1.1.0`** (Original `v1.0.0` posted December 15, 2026) · **MSC 2020:** `11M06`, `11M26` · **arXiv class:** `math.NT`  
[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25219261.svg)](https://doi.org/10.5281/zenodo.25219261) [![v1.0.0 DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25219262.svg)](https://doi.org/10.5281/zenodo.25219262)

[Zenodo Preprint (Concept DOI)](https://doi.org/10.5281/zenodo.25219261) · [Original v1.0.0 (Dec 15, 2026)](https://doi.org/10.5281/zenodo.25219262) · [Preprint PDF](release/simple_zeros_beyond_unit_band.pdf) · [AMS-LaTeX source](release/simple_zeros_beyond_unit_band.tex) · [Markdown](release/simple_zeros_beyond_unit_band.md) · [1-second rational verifier](release/verify.py) · [SHA256SUMS](release/SHA256SUMS)

---

## Main Unconditional Result

Let $N(T)$ count all nontrivial zeros of the Riemann zeta function $\zeta(s)$ with $0 < \Im\rho \le T$ **with multiplicity**, and let $N_s(T)$ count those lying on the critical line $\Re s = 1/2$ with multiplicity **one**. Put
$$\kappa_s \;=\; \liminf_{T \to \infty} \frac{N_s(T)}{N(T)}.$$

This repository provides the complete self-contained preprint and a zero-dependency Python verifier proving **unconditionally** (assuming **neither** the Riemann Hypothesis, **nor** the GUE conjecture, **nor** any prime-pair conjecture) that:

- **Theorem B (longer mollifier, $\le T^{0.570}$):** **$\kappa_s > 67.388236\%$** (`84235295969786888843313015946892319 / 125000000000000000000000000000000000 = 0.6738823677582951...`)
- **Theorem A (short mollifier, $\le T^{0.499}$, no long-mollifier dispersion theorem):** **$\kappa_s > 67.302037\%$** (`336510186426398389403664213710102591 / 500000000000000000000000000000000000 = 0.6730203728527967...`)

### Same-Convention Unconditional Comparison ($N_s(T)/N(T)$, Zero RH)

| Unconditional Work | Spectral / Mollifier Regime | Unconditional Lower Bound on $\kappa_s$ | Reference / Moment Input |
| :--- | :--- | :---: | :--- |
| Alpöge–Furman (2026) | Unit band $[-1, 1]$ | `> 67.250070%` ($\tfrac32 - \tfrac1{\sqrt2}\cot\tfrac1{\sqrt2}$) | [arXiv:2608.13637](https://arxiv.org/abs/2608.13637) |
| **Yi Liu — Theorem A (2026)** | Beyond unit band, mollifier $\le T^{0.499}$ | **`> 67.302037%`** | Functional equation & separated frequencies (no dispersion theorem) |
| Knausgård (2026) | Beyond unit band | `67.353820%` (`1669159/2478195`) | [arXiv:2610.08965](https://arxiv.org/abs/2610.08965), Theorem 1.3 |
| **Yi Liu — Theorem B (2026)** | Beyond unit band, mollifier $\le T^{0.570}$ | **`> 67.388236%`** (**`+0.034416 pp`** over Knausgård) | Pratt–Robles ([arXiv:1706.04593v3](https://arxiv.org/abs/1706.04593v3), Thm 1.2, last case; *Res. Number Theory* **4**, Art. 9, 2018) |

> **Scope clarification:** All bounds above are **100% unconditional** and are strictly distinct from RH-conditional or RH-replayed pair-correlation bounds.

---

## Abstract

We prove unconditionally that more than 67.388236% of the nontrivial zeros of the Riemann zeta function are simple and lie on the critical line $\Re s = 1/2$, where the denominator $N(T)$ counts all nontrivial zeros with multiplicity. Using the same bounded-inertia spectral inequality beyond the unit band $[-1, 1]$, Theorem A establishes $\kappa_s > 67.302037\%$ with a short mollifier of length at most $T^{0.499}$ (requiring no long-mollifier dispersion theorem), and Theorem B establishes $\kappa_s > 67.388236\%$ using the shifted twisted second moment of Pratt and Robles at length at most $T^{0.570}$. On the same unconditional convention, Theorem B improves upon the unit-band bound $>67.25007\%$ of Alpöge–Furman and the beyond-unit-band bound $1669159/2478195 \approx 67.35382\%$ of Knausgård (Theorem 1.3). We bound the contribution of two opposite corners of a self-adjoint operator by a function of their singular values; a smooth-cutoff divisor identity, a weighted common contraction, and equal-ratio grouping reduce the estimates to integrals involving four divisor variables with atomic mass at the inner join. Neither bound assumes the Riemann hypothesis, the GUE conjecture, or a prime-pair conjecture. A zero-dependency Python script checks all finite inequalities in Section 6 in about one second using exact integer and rational arithmetic only.

---

## Method in Brief

1. **Bounded-inertia self-adjoint zero count (§2)**: Forms a trace-class self-adjoint operator $A$ over all complex ordinates (pairing off-line mirror zeros), proves $\operatorname{Tr} k(A) \le 2N + s_J + o(N)$, removes two opposite corner squares beyond the unit band $[-1,1]$ at a bounded singular-value cost $\mathcal{C}(X)$, and evaluates the complement inside $[-1,1]$.
2. **Smooth-cutoff Dirichlet approximation and frequency measures (§3)**: Uses $D_0(s) = \sum_{j\ge 1} \eta_0(j/T^2) j^{-s}$ with $\eta_0 \in C_c^\infty([0,\infty))$ and establishes arbitrary power saving $\partial_t^r(D_0 - \zeta) = O_{B,r}(T^{-B})$ via Poisson summation and meromorphic continuation of the zero-mode integral, yielding the limiting frequency measures.
3. **Weighted-gauge factorization and shared contraction inequality (§4)**: Factors the removed corner operator through one weighted common contraction tested simultaneously across products, isolating the actual diagonal and extracting two distinct lower bounds from the same data.
4. **Equal-ratio grouping and four-variable divisor measure (§5)**: Removes the diagonal before grouping equal ratios in the short divisor factor, reducing the off-band cost to explicit four-variable divisor integrals with atomic mass at the inner join.
5. **Exact finite rational certificate (§6)**: Evaluates every finite integral and budget inequality in exact integer and rational arithmetic (`fractions.Fraction`, zero floating-point operations). An independent Appendix proves two signed pairings for the short divisor factor that do not enter Theorems A or B.

---

## One-Second Reproduction (Python Standard Library Only)

With Python 3.9+ and assertions enabled:

```bash
git clone https://github.com/xbx61/simple-zeros-beyond-unit-band.git
cd simple-zeros-beyond-unit-band/release
python3 verify.py
```

`verify.py` uses **only the Python standard library**, runs in **~1 second**, and exits with code `0` after checking:
- SHA-256 digests of all 9 files in `release/SHA256SUMS` and absence of extra files;
- AST inspection of `verify.py` and `cert_geo815g.py` confirming zero floating-point or complex literals;
- Exact integer/rational reproduction of `exact.log`, all 38 printed table entries, and both exact endpoint fractions;
- Independent bounds from the rounded table, the five-term divisor coefficient identity through `4096`, and auxiliary rational checks.

Optional independent numerical check (NumPy 24-/48-point Gauss–Legendre quadrature; plays no role in the proof):

```bash
python3 crosscheck.py
```

---

## Version History, Scope & AI-Assisted Research Disclosure

- **`v1.1.0` (December 30, 2026 — current)**: Updates only the title, abstract, literature comparison table, and bibliographic metadata for clarity and discoverability. **All mathematical proofs (Sections 1–6 and Appendix), all 38 table values, both exact rational endpoints, and all five verification/log files (`cert_geo815g.py`, `verify.py`, `crosscheck.py`, `exact.log`, `crosscheck.log`) are byte-for-byte identical to `v1.0.0`.**
- **`v1.0.0` (December 15, 2026 — original timestamp anchor, Git tag `v1.0.0`, Zenodo DOI [10.5281/zenodo.25219262](https://doi.org/10.5281/zenodo.25219262))**: Original release (*Simple zeros on the critical line beyond the unit band*). Original PDF SHA-256: `8f9b434cc4ab0eb4d8880c31a52243378581eb3176d8dc25b6245f348965bf54`; original ZIP SHA-256: `2bc26b4ffc44ced5aa756125ed1d80a26a6b7fe026e82a5dc3cdf3654de40922`.
- **Verification boundary**: `verify.py` machine-checks all finite rational inequalities in Section 6 and the file manifest. Sections 2–5 and the Appendix are human-readable analytic proofs (preprint; not yet externally peer-reviewed and not formalized in Lean 4).
- **AI-assisted research disclosure**: AI language models were used as computational, verification, and drafting assistants under the sole authorship, mathematical direction, and responsibility of the human author (**Yi Liu**, ORCID `0009-0009-7249-8489`).

---

## Repository Layout & Canonical v1.1.0 Digests

```text
simple-zeros-beyond-unit-band/
├── README.md                              # Overview, comparison table, reproduction, disclosure, citation
├── LICENSE                                # MIT (code) + CC BY 4.0 (manuscript)
├── CITATION.cff                           # Machine-readable citation metadata (DOI + ORCID + MSC)
├── .gitattributes                         # Preserves exact bytes in release/ across all OS
└── release/                               # Self-verifying release bundle (v1.1.0; proofs/code byte-identical to v1.0.0)
    ├── simple_zeros_beyond_unit_band.pdf  # Canonical typeset preprint PDF (v1.1.0)
    ├── simple_zeros_beyond_unit_band.tex  # Self-contained AMS-LaTeX source (v1.1.0)
    ├── simple_zeros_beyond_unit_band.md   # Markdown source (v1.1.0)
    ├── cert_geo815g.py                    # Exact integer/rational certificate (unchanged from v1.0.0)
    ├── verify.py                          # Master offline verifier (unchanged from v1.0.0)
    ├── crosscheck.py                      # Optional NumPy quadrature check (unchanged from v1.0.0)
    ├── exact.log                          # Deterministic rational reference output (unchanged from v1.0.0)
    ├── crosscheck.log                     # Reference numerical diagnostic output (unchanged from v1.0.0)
    ├── README.md                          # Release-level verification notes (v1.1.0)
    └── SHA256SUMS                         # Checksum manifest for the 9 release files (v1.1.0)
```

- **Zenodo Concept DOI (all versions)**: [10.5281/zenodo.25219261](https://doi.org/10.5281/zenodo.25219261)
- **Original v1.0.0 DOI (Dec 15, 2026)**: [10.5281/zenodo.25219262](https://doi.org/10.5281/zenodo.25219262)
- **Canonical v1.1.0 PDF** (`release/simple_zeros_beyond_unit_band.pdf`) SHA-256: `9d0f94bed77763e52925c142e5351f5eeb12b63beb518429c675d64accb7399e`
- **Packaged v1.1.0 archive** (`simple_zeros_beyond_unit_band_v1.1.0.zip`) SHA-256: `6a0739ddd56d86715ba9e6950aaff69ef9fa06232e75254100fb76c96faf82e8`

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
  title        = {More than 67.388236\% of the Nontrivial Zeros of the Riemann Zeta Function Are Simple and Lie on the Critical Line: An Unconditional Bound via Spectral Analysis Beyond the Unit Band},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.1.0},
  doi          = {10.5281/zenodo.25219261},
  url          = {https://doi.org/10.5281/zenodo.25219261},
  note         = {Unconditional preprint v1.1.0 (original v1.0.0 posted December 15, 2026, DOI 10.5281/zenodo.25219262) and exact rational verification archive; GitHub: https://github.com/xbx61/simple-zeros-beyond-unit-band}
}
```
