# Relative periods and annular scattering in quartic open FJRW theory

Fourth edition · 20 December 2026 · [Abstract and citation](https://bwuebben.github.io/papers/fjrw-annular-scattering/) · [Zenodo archive](https://doi.org/10.5281/zenodo.23643218)

Earlier versions circulated as *Annular scattering in quartic open FJRW theory*. [Third edition](https://doi.org/10.5281/zenodo.25398559) · [Fourth edition](https://doi.org/10.5281/zenodo.25464830)

- [`fjrw-annular-scattering.pdf`](fjrw-annular-scattering.pdf) is the compiled
  manuscript.
- `main.tex`, `references.tex`, `sections/`, and `figures/` are the complete
  LaTeX source. Build with `latexmk -pdf main.tex` from this directory.
- `src/` contains exact checks of the finite algebraic and combinatorial
  identities used in the paper.

## Running the checks

Run from the repository root. The Python programs need SymPy; two of them
import the shared module `src/a_invariants.py`.

```sh
python3 fjrw-annular-scattering/src/check_rooted_transport.py
python3 fjrw-annular-scattering/src/check_support_rule.py
python3 fjrw-annular-scattering/src/check_two_label_endpoint.py
python3 fjrw-annular-scattering/src/check_pole_selection.py
python3 fjrw-annular-scattering/src/check_positive_descendents.py
python3 fjrw-annular-scattering/src/check_relative_periods.py
python3 fjrw-annular-scattering/src/check_reduced_coefficients.py
python3 fjrw-annular-scattering/src/reduced.py 4 4 1,0,1,4 0,1,1
python3 fjrw-annular-scattering/src/check_marginal_saito_series.py
python3 fjrw-annular-scattering/src/check_mixed_primary_saito_slice.py
python3 fjrw-annular-scattering/src/check_three_paths.py
for f in fjrw-annular-scattering/src/*.sage; do sage "$f"; done
```

| Program | Section | What it checks |
|---|---|---|
| `check_rooted_transport.py` | 5, 8, 9 | the obstruction to descent, cut multipliers, singleton tower, orientation signs and pole orders at the marked facet |
| `check_p112_degeneration.sage` | 4, 5, App. A | the degeneration of the quartic pencil, the cofactor lattice, the parity cover, the monodromies and the core holonomy |
| `check_support_rule.py` | 4 | the cofactor as the Legendre transform of a quadratic function, its equivariance under exchanging $x$ and $y$, and the annihilator rule |
| `check_stopped_pro_log_charts.sage` | 4, 7 | root degrees and local root data at the singular points |
| `check_singleton_scattering.sage` | 5 | the ordered factorization at the joint through total degree ten, and consistency around the joint |
| `check_outward_cap_valuations.sage` | 7 | exit data of the walls at the boundary of the disk |
| `check_outward_affine_caps.sage` | 7 | the outward flares on the two boundary circles |
| `check_horizontal_cap_atlas.sage` | 7, App. A | development of the two boundary circles and separation of the exits |
| `check_regular_log_refinement.sage` | 7, App. C | the non-regular point where three root divisors meet, and the regular dominating presentation |
| `check_gkt_labelled_transport.sage` | 8 | the labelled critical-algebra embedding and the retwisting obstruction |
| `check_gkt_wall_operation.sage` | 2, 8 | two labels of twists (1,0) and (0,1): the GKT transition and the wall factors |
| `check_gkt_three_label_operation.sage` | 8 | three-label truncations of the all-order factorization |
| `check_gkt_four_label_operation.sage` | 8 | four-label truncations of the all-order factorization |
| `check_three_paths.py` | App. D | products in the free algebra for the three paths of Example D.5 |
| `check_residual_associator.sage` | App. D | the degree-weighted residual associator |
| `check_period_module_intertwiner.sage` | App. E | transport of the twisted de Rham complex |
| `check_marginal_calibration.sage` | App. F | the normalization on the marginal line |
| `check_marginal_saito_series.py` | App. F | the primary marginal Saito series |
| `check_mixed_primary_saito_slice.py` | App. F | the first mixed primary slice |
| `check_two_label_endpoint.py` | 2, 3, 9 | the two-label truncations, the maximal normal form and the period classes |
| `check_pole_selection.py` | 3, 9 | both quartic reductions through degree 12, the change of variables, the chamber equations and 65,395 distinct valuation vectors |
| `check_positive_descendents.py` | 3, 10 | 147 positive-descendent systems, comparing inversion, both reductions and the chamber equations on 9,261 supports |
| `check_relative_periods.py` | 3 | homogeneous period kernels, residues and the coordinate change in Example 3.6 |
| `check_reduced_coefficients.py` | 10 | partition minors, chamber equations, the first carry and comparison with Hamiltonian reduction |
| `reduced.py` | 10 | exact coefficients at both endpoints, with arguments r, s, then twist pairs and descendent degree with optional multiplicity |

The programs verify finite algebraic identities. The geometric statements of
the paper are proved in the manuscript.
