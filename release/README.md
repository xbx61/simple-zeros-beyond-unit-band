# More than 67.388236% of the Nontrivial Zeros of the Riemann Zeta Function Are Simple and Lie on the Critical Line

**An Unconditional Bound via Spectral Analysis Beyond the Unit Band**

**Yi Liu** ([ORCID: 0009-0009-7249-8489](https://orcid.org/0009-0009-7249-8489)) · [shanghaiafei61@gmail.com](mailto:shanghaiafei61@gmail.com)  
Preprint v1.1.0 · December 2026 (Release 82.1; v1.0.0 posted December 15, 2026, DOI `10.5281/zenodo.25219262`)

[Read the preprint](simple_zeros_beyond_unit_band.pdf) · [Markdown](simple_zeros_beyond_unit_band.md) · [TeX source](simple_zeros_beyond_unit_band.tex)

For zeros of the Riemann zeta function with positive imaginary part up to a given height, let the numerator count simple zeros on the critical line and the denominator count all nontrivial zeros with multiplicity. The paper gives two unconditional lower bounds for the lower limit of this ratio as the height tends to infinity, improving unconditionally upon Alpöge–Furman (`>67.25007%`, unit band) and Knausgård (`1669159/2478195 ≈ 67.35382%`, arXiv:2610.08965, Theorem 1.3).

| Result | Maximum mollifier length | Lower bound | Moment input |
| --- | --- | --- | --- |
| Theorem A | $T^{0.499}$ | $>67.302037\%$ | Functional equation and frequency separation |
| Theorem B | $T^{0.570}$ | $>67.388236\%$ | Pratt and Robles, Theorem 1.2, last case |

The two arguments use neither the Riemann hypothesis, the GUE conjecture nor a prime-pair conjecture. Sections 2–5 contain the analytic proof. Section 6 gives the finite estimates. The appendix treats a separate signed pairing.

## Reproduce the finite bounds

Extract the release ZIP into an empty directory. In that directory, with Python 3.9 or later and assertions enabled, run

```sh
python3 verify.py
```

This command requires only the Python standard library. It normally takes about one second on the reference machine. The expected exit code is 0. The program checks the following items.

- The nine files listed in [SHA256SUMS](SHA256SUMS) and the absence of extra files in the extraction directory.
- The syntax trees of [verify.py](verify.py) and [cert_geo815g.py](cert_geo815g.py) for floating-point and complex literals.
- The exact integer and rational calculation against [exact.log](exact.log), all 38 printed table entries and both exact endpoint fractions.
- Independent bounds from the rounded table, the coefficient identity through 4096, and auxiliary rational checks.

Run the verifier on an unmodified extraction. Keep Git metadata, TeX build products and new logs outside this directory. Python bytecode caches are ignored. On systems with GNU coreutils one can also run `sha256sum -c SHA256SUMS`.

## Optional numerical check

With NumPy installed, run

```sh
python3 crosscheck.py
```

[The numerical script](crosscheck.py) evaluates the integrals independently using 24- and 48-point Gaussian quadrature. [The sample output](crosscheck.log) was generated with Python 3.12.16 and NumPy 2.3.5. Last digits may vary across platforms. Floating-point output plays no role in the rational bounds.

## Analytic scope, version history and AI disclosure

Version `v1.1.0` updates only the title, abstract, and bibliographic presentation metadata of `v1.0.0` (December 15, 2026; DOI `10.5281/zenodo.25219262`). All mathematical proofs (Sections 1–6 and Appendix) and all five verification/log files (`cert_geo815g.py`, `verify.py`, `crosscheck.py`, `exact.log`, `crosscheck.log`) are byte-for-byte unchanged from `v1.0.0`. AI language models were used as computational, verification, and drafting assistants under the sole authorship and responsibility of the human author.

For the longer mollifier, the precise source is [Pratt and Robles, arXiv:1706.04593v3](https://arxiv.org/abs/1706.04593v3), 1 June 2018, equation (1.6) and Theorem 1.2, last case, pp. 3–4. The authors acknowledge the correction on p. 21. The [journal article](https://doi.org/10.1007/s40993-018-0103-4) appeared in *Research in Number Theory* **4**, article 9 (2018).

The verification scripts cover finite calculations. Assessment of the limiting arguments, the operator inequalities and the use of the moment theorem requires reading the proof.

## Citation and file integrity

Yi Liu. *More than 67.388236% of the Nontrivial Zeros of the Riemann Zeta Function Are Simple and Lie on the Critical Line: An Unconditional Bound via Spectral Analysis Beyond the Unit Band*. Preprint v1.1.0, December 2026 (Concept DOI `10.5281/zenodo.25219261`; original v1.0.0 posted December 15, 2026, DOI `10.5281/zenodo.25219262`).

The canonical v1.1.0 PDF SHA-256 digest is

```text
9d0f94bed77763e52925c142e5351f5eeb12b63beb518429c675d64accb7399e
```

Original v1.0.0 PDF SHA-256 (December 15, 2026): `8f9b434cc4ab0eb4d8880c31a52243378581eb3176d8dc25b6245f348965bf54`.

Distribute the PDF from this archive unchanged. For a local typeset copy, copy the self-contained TeX source to a separate directory and run pdfLaTeX twice there. A different TeX installation may produce different bytes.
