# Failure of Two-Term Weyl Laws on Geodesic Distance Balls in Complete Negatively Curved Manifolds

**Peiwei Wu and Qian Peng** · Preprint v1.0.0 · December 29, 2026  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/failure-two-term-weyl-laws-geodesic-distance-balls-negative-curvature)

## Result

For every $d\ge 2$ there is a complete smooth metric on $\mathbb{R}^d$ of variable, strictly negative sectional curvature and a closed geodesic distance ball on which both the Dirichlet and the Neumann two-term Weyl laws fail. The metric that determines the billiard trajectories also determines the distance to the center.

An open set in the full collision section has one common return time. For each boundary condition there are arbitrarily large centers $\lambda$ with at least $c\lambda^{d-1}$ eigenfrequencies, counted with multiplicity, in $[\lambda-C/\lambda,\lambda+C/\lambda]$. The centers may depend on the boundary condition. This excludes every pair of constant coefficients in a two-term expansion with remainder $o(\lambda^{d-1})$.

## Reading guide

| Sections | Argument |
| --- | --- |
| 1–2 | Theorem 1 and the obstruction to using a diameter as the axis of an open periodic family |
| 3–4 | Six reflected legs on a surface, inversion of the scalar action and convergence of the corrections |
| 5–6 | Equal transverse rotations for $d\ge3$, clearance of the chords and exact matching of the center distance |
| 7 | The reflected half-wave at the common time and a positive spectral weight argument for both boundary conditions |

## Reproduction

Run the following from the directory containing this file. Check the distributed files before rebuilding the PDF, whose bytes can depend on build time and the local TeX bundle.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
```

The checksum manifest covers `main.tex`, `main.pdf`, `verify.py`, `README.md` and `CITATION.cff`. The deposit metadata are in [`.zenodo.json`](.zenodo.json). All references are embedded in the LaTeX source.

The script uses only the Python 3 standard library and exits with a nonzero status if a check fails. Exact arithmetic covers the screen matrices, interval coverage, Riccati bounds, sampled eikonal identities, selected exponents and selected winding periods. Numerical tests cover radial shooting, Jacobi fields, sampled axis curvatures, chord clearance and the action integral. The axis sample uses $Q=256$ and the clearance sample uses $Q=2^{18}$. They are separate tests.

The checks of the shell and cluster powers are arithmetic. The proofs of smooth convergence, the return on an open set, strict negativity through the metric changes, the exact distance level and the spectral conclusions are in the paper.
