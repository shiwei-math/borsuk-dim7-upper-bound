# A 33-Part Borsuk Bound in Dimension Seven, Four-Dimensional Generalized Permutahedra, and Projector Secant Covers

**Author:** Shiwei Chen (Nanjing Tech University)  
**ORCID:** [0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)  
**Contact:** `zabc@njtech.edu.cn`

## Overview

This repository contains the manuscript (`main.tex` / `main.pdf`) and exact rational/integer verification companion (`verify_certificates.py`) for the following results on Borsuk's covering problem in dimensions $4 \le d \le 8$:

1. **Seven-dimensional universal upper bound:** A $30$-cell closed nonobtuse cover of $S^4$ obtained via the hyperplane section $H = \{x \in \mathbb{R}^6 : x_1 + x_2 + x_3 = 0\}$ ($N_5 \le 30$), yielding $b(7) \le 33$ for all bounded subsets of $\mathbb{R}^7$ and $b(K) \le 32$ in the diametral-contact case.
2. **Four-dimensional generalized permutahedra:** Every Minkowski sum $P + A \subset \mathbb{R}^4$, where $P$ is an invertible affine image of a full-dimensional $4$-dimensional generalized permutahedron and $A$ is any nonempty compact set, admits a strict $5$-part cover with an explicit diameter gap.
3. **Bent-cut contact criterion:** A two-contact criterion guaranteeing $b(K) \le N_{d-2} + 2$ without imposing upper bounds on diameter midpoints.
4. **Linear deformations of the real four-state projector set:** Every linear image $\mathcal{X} = \{L(P_x - I/4)\}$ with $\frac{1}{2}\operatorname{diam}(\mathcal{X})^2 < \|L\|_{\mathrm{op}}^2$ (and its convex hull) admits a strict $9$-cover, improving to $7$ parts when the isotropic quartic vanishes identically.
5. **Static coloring obstruction:** No fixed $5$-coloring of the $4$-dimensional Jung ball $B^4(\sqrt{2/5})$ strictly covers all countable compact diameter-$1$ subsets.

## Verification

Run the exact verification script (Python 3.10+, standard library only, zero floating-point arithmetic):

```bash
python verify_certificates.py
```

## Building the PDF

```bash
tectonic main.tex
```

or with any standard `pdflatex` distribution (`pdflatex main.tex`).
