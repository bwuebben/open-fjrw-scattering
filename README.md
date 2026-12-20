# Open FJRW wall crossing and annular scattering

**Bernd Johannes Wuebben** · Preprints · 20 December 2026

| Manuscript | Original date | All versions on Zenodo |
| --- | --- | --- |
| [The central-charge threshold for primary wall-crossing in two-variable open FJRW theory](https://bwuebben.github.io/papers/fjrw-central-charge-threshold/) | 24 August 2026 | [10.5281/zenodo.23643210](https://doi.org/10.5281/zenodo.23643210) |
| [Slope-ordered factorization of wall-crossing in two-variable open FJRW theory](https://bwuebben.github.io/papers/fjrw-slope-ordered-factorization/) | 24 August 2026 | [10.5281/zenodo.23643214](https://doi.org/10.5281/zenodo.23643214) |
| [Relative periods and annular scattering in quartic open FJRW theory](https://bwuebben.github.io/papers/fjrw-annular-scattering/) | 29 September 2026 | [10.5281/zenodo.23643218](https://doi.org/10.5281/zenodo.23643218) |
| [Simultaneous residues of rational differentials and Hamiltonian wall-crossing](https://bwuebben.github.io/papers/fjrw-simultaneous-residues/) | 18 December 2026 | [10.5281/zenodo.25403221](https://doi.org/10.5281/zenodo.25403221) |
| [Witten bundles, residue equations and wall-crossing on graded spin disks](https://bwuebben.github.io/papers/fjrw-graded-spin-disks/) | 18 December 2026 | [10.5281/zenodo.25403261](https://doi.org/10.5281/zenodo.25403261) |
| [Signed residue correspondences and wall-crossing on graded spin disks](https://bwuebben.github.io/papers/fjrw-signed-residues/) | 19 December 2026 | [10.5281/zenodo.25418860](https://doi.org/10.5281/zenodo.25418860) |
| [Integral periods of simultaneous residues on pointed lines and graded spin disks](https://bwuebben.github.io/papers/fjrw-residue-periods/) | 19 December 2026 | [10.5281/zenodo.25423365](https://doi.org/10.5281/zenodo.25423365) |
| [Theta bases for hyperbolic monodromy on a sextic scattering surface](https://bwuebben.github.io/papers/fjrw-theta-bases/) | 19 December 2026 | [10.5281/zenodo.25423372](https://doi.org/10.5281/zenodo.25423372) |

The archive links identify all versions of each preprint. Earlier versions
of Paper 3 circulated as *Annular scattering in quartic open FJRW theory*.
[The third edition](https://doi.org/10.5281/zenodo.25398559) retains the
numbering cited by Papers 4 and 5.

Gross, Kelly and Tessler constructed genus-zero open FJRW invariants for the
Landau--Ginzburg model

```math
(W,G)=(x^r+y^s,\mu_r\times\mu_s)
```

and a wall-crossing group describing their dependence on canonical boundary
conditions. These papers determine where wall-crossing begins, factor the
wall-crossing transformations along rays of boundary degrees, and, for the
quartic theory, construct an integral-affine annulus carrying a wall
structure and compare it with GKT wall-crossing. Papers 4 and 5
compute wall coefficients by prescribing residues of rational differentials
and compare those counts with zeros of Witten multisections on graded spin
disks. Paper 6 determines when these signed configurations can vary
with the targets while the two ends of the homotopy stay fixed. Paper 7 computes the integral degrees of cycles over the residue phases.
Paper 8 determines which one-circuit domains on the sextic surface admit a full
theta basis. References to GKT use
version 3 of [*Open FJRW theory and mirror
symmetry*](https://arxiv.org/abs/2203.02435), published in *Geometry &
Topology* 30 (2026), 2779--2960.

## Manuscripts

### Paper 1: The central-charge threshold

[`central-charge-threshold/central-charge-threshold.pdf`](central-charge-threshold/central-charge-threshold.pdf)
proves the prediction of Gross, Kelly and Tessler for the simple
singularities in this family. The genus-zero primary counts are independent
of symmetric canonical boundary conditions exactly below central charge one.
For fixed nonempty interior data, once the counts on proper subsets are
known, one linear equation relates the counts for the admissible boundary
profiles whenever these exist. At or above the threshold, dependence first
occurs with two primary insertions if both exponents are at least four
and with three otherwise. A single first descendent of any narrow twist
suffices at every central charge.

Theorem 1.2 proves simple transitivity on symmetric systems of values
after adjoining the reciprocal rescalings from critical disks with two
boundary marks. This is the result cited as Proposition 1.4 of the
[previous edition](https://doi.org/10.5281/zenodo.25385811) in Paper 2.
Section 5 gives the primary potentials for types A, D₄, E₆ and E₈.

### Paper 2: Slope-ordered factorization of wall-crossing

[`slope-ordered-factorization/slope-ordered-factorization.pdf`](slope-ordered-factorization/slope-ordered-factorization.pdf)
proves that the wall term of each critical graph lies on the ray spanned by its
numbers of boundary marked points, and that the transformation between the
two extremal systems of invariants factors uniquely into automorphisms
supported on these rays, ordered by slope. Theorem 8.1 realizes the factors on disjoint
intervals of one homotopy, smooth on each graph with fixed descendents.
The construction permits arbitrary compatible symmetric endpoints and any
fixed order on the rays.

Above central charge one, the first primary degree admitting two critical
graphs is exactly where a single normal-form homotopy ceases to suffice in
slope order. With arbitrary subset times, a choice of twists at that degree
forces a two-ray jump except for (3,7) and (4,5), up to exchange. On sufficiently many labels of
maximal twist, every ordering forces a two-ray jump on some subset of that
degree (Theorem 7.1). For the quintic, the labelled invariant 1/5 gives the symmetric initial coefficient
1/30 after division by 3!. The closed correlators are checked against the
open topological recursion with Sage and admcycles.

### Paper 3: Relative periods and annular scattering in quartic open FJRW theory

[Paper III](fjrw-annular-scattering/fjrw-annular-scattering.pdf)
asks why consistency gives $-3/4$ on the first mixed ray while the
transition between extremal potentials gives $1/4$. Both operations
preserve the same relative periods. What determines the mixed coefficient $12$?

For the first descendents of twists $(1,0)$ and $(0,1)$, Theorem A
characterizes the chamber orbit on finite labelled truncations with
the prescribed first-order determinant. One real arc detects the relative
class on each graded component. Holomorphic extension on the completed
quartic and over infinity in the rescaled family selects the form
$(1+T_1X+T_2Y)\,dX/(4Y^3)$.

Theorem B recovers this form on the prescribed quartic by matching the
infinitesimal actions at the two joints. The actual character return
around the chosen core preserves no nonconstant algebraic pencil at
parameter order zero, even on finite covers. Section 9 explains how two
paths to the same marked divisor can select opposite extrema. Section 10
computes reduced coefficients for general Fermat pairs.

For a shorter reading route, follow Sections 2 and 3, the crossing
factors on page 41, the action on functions in Theorem 5.7, Section 6
and the concluding calculation on page 75.

### Paper 4. Simultaneous residues of rational differentials and Hamiltonian wall-crossing

[The simultaneous residue problem](fjrw-simultaneous-residues/fjrw-simultaneous-residues.pdf)
asks for two differentials whose finite simple poles are each other's double
zeros. The generic degree of the two projective residue lists determines
the logarithms in the ordered product of two elementary Hamiltonian flows.
The paper also computes the monodromy of a collision of poles and interprets
chamber transport by counting solutions with prescribed limiting behavior.

### Paper 5. Witten bundles, residue equations and wall-crossing on graded spin disks

[The graded spin disk construction](fjrw-graded-spin-disks/fjrw-graded-spin-disks.pdf)
computes signed critical counts by cutting homotopies at the critical
times. A local exchange of two times explains the change of the mixed
coefficient. Determinants of multiplication on spin divisors give the
residue equations after choices of frames and pole. At normalized boundary
strata the signs can be compared over each individual residue solution.
The geometric realization along a single degenerating homotopy with the
extremal ends fixed remains open.

### Paper 6. Signed residue correspondences and wall-crossing on graded spin disks

[The signed correspondence](fjrw-signed-residues/fjrw-signed-residues.pdf)
uses two first descendents in the quartic theory. With one simple zero
of weight ½ at each singleton event, fixed extremal ends and no additional
moving zeros on the critical disk, the prescribed radial placement is
regularly realizable on every parameter slice exactly when A²B admits a
logarithm. For a loop of winding m the two rooted zero surfaces have
signed intersections −2m and 2m with the sphere divisor. The theorem
uses ordinary real-face assembly. The choice of a preferred section
through a degeneration remains open.

### Paper 7. Integral periods of simultaneous residues on pointed lines and graded spin disks

[The period calculation](fjrw-residue-periods/fjrw-residue-periods.pdf)
compares the generic degree with the gcd over all binary trees. With three
zeros of one color and two of the other the numbers are 144 and 36. The
smooth numbered disk chart gives zero image for any continuous choice of
scales independent of the residue targets. The two-mark calculation shows
how changing the placement changes the signed sphere intersections.

### Paper 8. Theta bases for hyperbolic monodromy on a sextic scattering surface

[The lifting theorem](fjrw-theta-bases/fjrw-theta-bases.pdf)
corrects all orbit sums at once by conjugating the return. Among the
670 connected spanning graphs with one circuit on the twelve monomial
seams, 495 admit a full basis, four positive-trace exceptions fail at
first order, and 171 have negative trace. After allowing covers, 35 cases
remain undecided. The two peripheral maps recover the marked elliptic
curve when its interior coefficient is zero.

## Repository layout

```text
central-charge-threshold/      Paper 1 source and PDF
slope-ordered-factorization/   Paper 2 source and PDF
fjrw-annular-scattering/       Paper 3 source, PDF, and exact checks
fjrw-simultaneous-residues/    Paper 4 source, PDF, and exact checks
fjrw-graded-spin-disks/        Paper 5 source, PDF, and exact checks
fjrw-signed-residues/          Paper 6 source, PDF, and checks
fjrw-residue-periods/          Paper 7 source, PDF, and checks
fjrw-theta-bases/              Paper 8 source, PDF, checks, and circuit table
src/                            shared verification programs (Papers 1 and 2;
                                two Paper 3 checks import src/a_invariants.py)
```

Each manuscript builds independently with `latexmk -pdf main.tex` from its
source directory. Paper 3 has its own command list in
[`fjrw-annular-scattering/README.md`](fjrw-annular-scattering/README.md).

## Verification

The Python programs use exact integer, rational, and symbolic arithmetic. With
Python 3 and SymPy installed:

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
for f in src/*.py; do .venv/bin/python "$f"; done
```

For the calculation in Paper 2, Lemma 7.4, the following command also
derives the input coefficients and repeats the computation over the
rationals, comparing the integrals with integer shuffle counts.

```sh
.venv/bin/python src/check_homogeneous_orders.py --derive --exact
```

Paper 2's full Neveu--Schwarz and Ramond recursion check additionally requires
SageMath and [admcycles](https://pypi.org/project/admcycles/):

```sh
sage -pip install admcycles
sage src/verify_thm05_full.sage
```

That check reports 72/72 matching two-insertion instances and 105/105 matching
three-insertion instances.

Run the Paper 4 checks from the repository root with Python 3.11 or later,
SymPy and SageMath.

```sh
cd fjrw-simultaneous-residues/src
for f in check_degrees.py curves.py common.py transport.py check_monodromy.py; do python3 -B "$f"; done
sage -python -B check_residue_fibers.py 6
sage -python -B check_collisions.py
```

Run the Paper 5 checks from the repository root. These import the reduced
coefficient and residue routines from Papers 3 and 4.

```sh
cd fjrw-graded-spin-disks/src
for f in cuts.py geometry.py check.py check_phases.py; do python3 -B "$f"; done
sage -python -B intrinsic.py
```

For Paper 6, run these commands from the repository root with SymPy 1.14.
The first checks the specialized graphs on the exceptional walls.
The second includes exact root counts and numerical tracking of phases.

```sh
python3 fjrw-signed-residues/src/check_wall.py
python3 fjrw-signed-residues/src/check.py
```

The Paper 7 and 8 checks use Python 3.10 or later with its standard library.
The enumeration regenerates the circuit table. The next command verifies
the height certificates and obstructions by a second calculation.

```sh
python3 -B fjrw-residue-periods/src/check.py
python3 -B fjrw-residue-periods/src/exchange_check.py
python3 -B fjrw-theta-bases/src/domains.py
python3 -B fjrw-theta-bases/src/verify.py
python3 -B fjrw-theta-bases/src/peripheral.py
```

### Code map

Statement numbers refer to the PDFs in this repository.

| Programs | Statements checked |
|---|---|
| `check_simple_primary.py` | Paper 1, Propositions 8.1 and 8.2, including all 49 nonlinear terms for E₈ |
| `check_first_ordered_obstruction.py`, `check_unordered_obstruction.py` | Paper 2, Theorems 6.23 and 6.25, including the two cancellations and the mixed twists for (3,10) |
| `check_homogeneous_orders.py`, `check_simultaneous_orders.py` | Paper 2, Theorem 7.1, Proposition 7.2 and Lemma 7.4, including orders on 11, 23 and 11 labels |
| `census.py` | Paper 1: the ADE list, Theorem 1.2, Table 1, Propositions 1.3, 6.2 and 7.1, Lemma 6.1 |
| `gkt_algebra.py` | the GKT wall algebra: the count `N(J,d)`, bracket closure and the (1,1) exponent shift |
| `scattering.py` | the Hamiltonian bracket and leading-order scattering of two walls |
| `diagonal_wall_count.py` | Paper 2, Proposition 6.17 and Remark 6.22: `N_max(r,s;n)` and `N_2(r,s)` |
| `first_two_ray_diagonal.py`, `two_ray_forced.py` | Paper 2, Example 6.20 and Corollary 6.21: the two-ray string of `J = {(3,3)^5}` |
| `ray_accumulation.py`, `ray_density_exact.py` | Paper 2, Proposition 6.14: the ray set `R(a,b)` |
| `mirror_periods.py`, `oscillatory_check.py`, `a_invariants.py` | Paper 2: the periods and Gamma functional of Lemma 4.1, and the two-insertion relation (6) |
| `rspin.py`, `closed_fjrw.py`, `taut_m0n.py` | Paper 2, Section 9: the closed `x^5+y^5` correlators |
| `verify_thm05.py`, `verify_thm05_full.sage` | Paper 2, Section 9: the open topological recursion (narrow sectors; all 72 and 105 instances) |
| `canonical_diagram.py`, `mixed_sector.py`, `transport_engine.py` | Paper 2: the ray factors of Theorem 1.1 through deformation degree four (Example 5.1, Remark 4.2, eq. (5)) and Theorem 1.3 in these sectors |
| `anchor_induction.py`, `backscatter.py`, `canonical_seeds.py`, `farside_test.py`, `seed_chain_formula.py` | Paper 2, Section 6: Proposition 6.5, Theorem 6.7, Lemma 6.9, Proposition 6.10, Examples 6.12 and 6.13 |

## References

- M. Gross, T. L. Kelly, and R. J. Tessler, [*Open FJRW theory and mirror
  symmetry*](https://arxiv.org/abs/2203.02435), *Geom. Topol.* 30 (2026),
  2779--2960.
- M. Gross, T. L. Kelly, and R. J. Tessler, [*Open enumerative geometries for
  Landau--Ginzburg models*](https://arxiv.org/abs/2602.12707).
- R. Maher, [*Predictions in open Fan--Jarvis--Ruan--Witten theory via mirror
  symmetry, modularity and wall-crossing*](https://etheses.bham.ac.uk/id/eprint/15556/),
  Ph.D. thesis, University of Birmingham, 2024.

## License

The manuscript sources and PDFs are licensed under CC BY 4.0. The verification
code is licensed under the MIT License. See [`LICENSE`](LICENSE).
