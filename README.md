# A 30-cell nonobtuse cover of the four-sphere and a 33-part Borsuk bound in dimension seven

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25377648.svg)](https://doi.org/10.5281/zenodo.25377648)

- **Archival Zenodo DOI:** [10.5281/zenodo.25377648](https://doi.org/10.5281/zenodo.25377648)

**Shiwei Chen**

Nanjing Tech University, Nanjing 211816, China

[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) · [ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)

[Preprint (PDF)](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify_certificates.py) · [Citation](CITATION.cff)

Manuscript dated December 18, 2026 (revised December 26, 2026) · MSC 2020 52A20, 52C17

## Result

Let $N_m$ be the least number of closed sets covering the unit sphere $S^{m-1}$ such that any two points in the same set have nonnegative inner product. Section 2 proves $N_5\le 30$ by restricting a six-dimensional parity construction to $x_1+x_2+x_3=0$: six signed axes and 24 even sign words suffice.

Every bounded set $K\subset\mathbb R^7$ of positive diameter $D$ admits a partition into at most **33 parts** of diameter strictly less than $D$. **32 parts** suffice if two points of the closure of $K$ on the minimum enclosing sphere are at distance $D$.

The comparison is with [NerimoZ, December 13, 2026, §§1–6](https://github.com/NerimoZ/borsuk-two-contacts/blob/600b85e3ec883ebe7966b2624caccee198c6cb90/two_contacts.tex). That paper gives 35 and 34 parts using 32 orthants. It supplies the parity assignment, generator argument and two-contact method, including the rotation and tilt. Appendix A gives the full reduction for the 30 section cones.

*Subsequent improvement:* [Chen Zhisui (December 21, 2026, Hexagon 2612.05638v1)](https://hexagonmath.org/2612.05638v1) subsequently proved $N_5\le 28$ and $b(7)\le 30$. This repository records our earlier bounds.

## Reproduce the checks

Use Python 3.10 or later with the standard library. The following commands were tested with Python 3.14.4. Only the first prints a success summary.

| Command | Exit | Expected result |
| --- | ---: | --- |
| `python -B verify_certificates.py` | 0 | All three groups match `EXPECTED` |
| `python -B -O verify_certificates.py` | 1 | The startup guard refuses disabled assertions |
| `python -B verify_certificates.py --mutate` | 1 | Reversing $e_4$ gives `AssertionError` for a generator product of $-2$ in cell `(3, 1)` (zero-based indexing) |
| `python -B verify_certificates.py --unknown-flag` | 2 | The command line is rejected |

- `PARITY_SECTION` checks 240 sign and minimum patterns, 96 odd-parity axis memberships, 66,798 ordered ambient generator products, and (as a consistency fingerprint) 2,380,326 ordered products among 8,106 section rays across the 30 cells.
- `COVERAGE_SAMPLE` explicitly reconstructs 5,000 seeded generic integer points of $H=\{x_1+x_2+x_3=0\}$ as nonnegative rational combinations of generators of their assigned cells, hitting all 30 labels.
- `THREE_CAP` verifies the quartic, the five transformed coefficients $(64/49,64/21,464/441,608/189,400/81)$ and the rational bounds used in the side cuts.

All arithmetic is integral or rational. The manuscript proves coverage including boundary points, the estimates over continuous parameter ranges, the simultaneous rotation, and the limiting and compactness arguments for strict diameter reduction.

## Build and cite

Run `tectonic main.tex` (tested with Tectonic 0.17.0). With a standard pdfLaTeX installation, run `pdflatex main.tex` at least twice to resolve cross-references.

[SHA256SUMS.txt](SHA256SUMS.txt) records the exact files in this version. Run `sha256sum -c SHA256SUMS.txt` where available before rebuilding. A new PDF may have a different creation timestamp.

Please cite the preprint using [CITATION.cff](CITATION.cff). The [MIT license](LICENSE) covers the manuscript source, PDF and verification code.

Generative language models assisted with the search for the hyperplane section, development and checking of the proofs, editing of the manuscript, and preparation of the verification code. The author takes full responsibility for the statements, proofs, references, and code.
