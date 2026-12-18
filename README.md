# Hidden constants of motion on a magnetic symmetry plane

[Eleven-page note](proof.pdf) · [Source with references](proof.md) · [Research record](log.md) · [Selected tool evidence](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions as proposers, 18 December 2026. For review.

For two positive axial frequencies of a static vacuum magnetic field, can a polynomial integral independent of energy exist on the midplane without translation or rotation symmetry? We give reductions for all degrees and several exclusions. The general question remains open to investigation.

| Scope | Result for review |
| --- | --- |
| One nonzero Laplacian eigenvalue | Symmetry is necessary (Section 3). |
| Finite exponential sums with polynomial factors and positive eigenvalues | Translation is necessary (Section 4). |
| Two positive frequencies, degree at most two | Symmetry is necessary (Section 5). The mixed-sign comparison has an explicit nonsymmetric integral. |
| Arbitrary finite degree | Leading-term tests in Section 6. For profiles from finite signed angular measures, symmetry is necessary by Section 7. |
| The two negative-ray integrals (19) added together | They pass the cubic leading-term test, but there is no independent polynomial integral through degree 16 (Section 8). |

## Verify the last row

With Python and python-flint installed, from this directory:

```sh
python3 -B verify.py
```

[Certificate](certificate.json) · [Verifier](verify.py) · [Taylor arithmetic](jet.py) · [Recorded output](verify.out)

The checker fixes the profiles, the origin, the radii 1 and 2 and 768-bit working precision. It builds the field coefficients from Bessel K and the matrix from the cleared derivative recursion (20), using ordinary Taylor coefficients in z and w. It locates ten to the indicated power times the determinant between the two signed integer endpoints. A nonzero enclosure excludes every degree through the indicated order as explained in the note. Ten modified inputs must fail; an actual translation-invariant example must retain zero in its determinant enclosure. Supply a different certificate path as the first argument to check a claim for the same instance without the rejection suite. Failure does not prove integrability.

## Other checks

```sh
python3 -B alternate.py
python3 -B algebra.py
```

- [Independent reconstruction](alternate.py) / [output](alternate.out). Numerical quadrature and integration by parts for the moments, implicit level curve, ordinary series reversion using Lagrange inversion and a second determinant. The final transformation is derived in Section 8. This calculation is not used for certification.
- [Exact algebra](algebra.py) / [output](algebra.out). Includes tests of the mixed-sign counterexample, commutators, two contours, single-mode reduction and 80,155 monomial cases of (12) through degree 12. Reversed-sign controls must fail. These checks supplement the analytic derivations.

The general arguments require expert review. To rebuild the PDF with Pandoc, pdfLaTeX, newtx, Source Sans Pro, needspace and [layout.tex](layout.tex):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) for literature and status checks, derivations, code, validation and writing. Python 3.12.3, SymPy 1.14.0, python-flint 0.9.0 (Arb), mpmath 1.3.0, Ruff, Pandoc, pdfLaTeX, Poppler, GitHub CLI, DataCite, arXiv, Crossref, OpenAlex, INSPIRE, Zenodo and Semantic Scholar. Human supervision and computational resources: 50% each. Text and data under CC BY 4.0; code under Apache-2.0. External sources retain their own terms.
