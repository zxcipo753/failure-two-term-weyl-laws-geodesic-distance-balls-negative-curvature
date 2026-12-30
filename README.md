# Failure of Two-Term Weyl Laws on Geodesic Distance Balls in Complete Negatively Curved Manifolds

**Peiwei Wu and Qian Peng**  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Revised manuscript source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)  
[First release, December 29, 2026](https://doi.org/10.5281/zenodo.25754188) · [Repository](https://github.com/zxcipo753/failure-two-term-weyl-laws-geodesic-distance-balls-negative-curvature)

The current source is an expanded draft for a proposed second release. The bundled `main.pdf` is the first-release PDF. The DOI above identifies that earlier text. The expanded results below are in `main.tex`.

## Results

A single complete smooth metric of variable negative curvature on $\mathbb R^d$ determines the distance ball, the geodesics and the reflection law. An open set in the full collision section has a common primitive length $T$. The metric agrees with the hyperbolic metric outside a compact set.

| Dimension | Prescribed least collision period | Periods allowing arbitrary $\lvert K+1\rvert<\varepsilon$ |
| --- | --- | --- |
| $d=2$ | Every integer $n\ge4$ | Every integer $n\ge4$ |
| $d\ge3$ | Every even $n\ge4$ | Every even $n\ge 2d$ |

On a surface a single primitive three-hit state can have return and length flat to infinite order, even with arbitrary pinching. Proposition 6 makes no positive-measure or spectral assertion for triangles.

For each of the Dirichlet and Neumann Laplacians, at least $c r^{d-1}$ eigenfrequencies counted with multiplicity lie in $[r-C/r,r+C/r]$ at every sufficiently large center of a progression of spacing $2\pi/T$. The two progressions coincide for even $n$ and differ by half a spacing for odd $n$. Both ordinary two-term Weyl laws fail.

For $d\ge3$, Corollary 2 characterizes when either law holds on every such ball in a Denjoy–Carleman class with normalized log-convex weights. The criterion is quasianalyticity. Even under prescribed pinching, one counterexample can belong to all Gevrey classes of order greater than one.

## Reading guide

| Sections | Argument |
| --- | --- |
| 1–2 | Theorem 1, Corollary 2 and the shear at normal incidence |
| 3–4 | Prescribed polygonal periods, including a perturbation of the square, inversion of the scalar action and the three-hit limit |
| 5–6 | Equal and complementary rotations, interpolation of radial Jacobi fields, distance matching and the regularity criterion |
| 7 | The localized half-wave and the weighted mass in each frequency cell |

## Reproduction

Check the supplied files before rebuilding. The checksum manifest includes the first-release PDF. A build of the revised source will replace it.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
```

The Python script uses the standard library. It checks selected algebraic identities and exponents in exact arithmetic, and samples Jacobi fields, curvature, chord separation and action integrals numerically. The short-period and large-period tests use different parameters. The existence, regularity, convergence, global geometric and spectral conclusions have analytic proofs in the manuscript.
