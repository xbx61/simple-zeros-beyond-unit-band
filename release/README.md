# Simple zeros on the critical line beyond the unit band

**Yi Liu** · [shanghaiafei61@gmail.com](mailto:shanghaiafei61@gmail.com)  
Preprint · December 2026 · Release 82.1

[Read the preprint](simple_zeros_beyond_unit_band.pdf) · [Markdown](simple_zeros_beyond_unit_band.md) · [TeX source](simple_zeros_beyond_unit_band.tex)

For zeros of the Riemann zeta function with positive imaginary part up to a given height, let the numerator count simple zeros on the critical line and the denominator count all nontrivial zeros with multiplicity. The paper gives two unconditional lower bounds for the lower limit of this ratio as the height tends to infinity.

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

## Analytic scope and version

The release fixes the smooth cutoff in Section 3.1 and gives the Poisson summation argument with derivatives in Section 3.2. For the longer mollifier, the precise source is [Pratt and Robles, arXiv:1706.04593v3](https://arxiv.org/abs/1706.04593v3), 1 June 2018, equation (1.6) and Theorem 1.2, last case, pp. 3–4. The authors acknowledge the correction on p. 21. The [journal article](https://doi.org/10.1007/s40993-018-0103-4) appeared in *Research in Number Theory* **4**, article 9 (2018).

The verification scripts cover finite calculations. Assessment of the limiting arguments, the operator inequalities and the use of the moment theorem requires reading the proof. “SEALED” identifies the fixed contents of this release. It does not denote external peer review or formal verification of the analytic proof.

## Citation and file integrity

Yi Liu. *Simple zeros on the critical line beyond the unit band*. Preprint, December 2026, version 82.1.

The canonical PDF has 17 pages. Its SHA-256 digest is

```text
8f9b434cc4ab0eb4d8880c31a52243378581eb3176d8dc25b6245f348965bf54
```

Distribute the PDF from this archive unchanged. For a local typeset copy, copy the self-contained TeX source to a separate directory and run pdfLaTeX twice there. A different TeX installation may produce different bytes.

