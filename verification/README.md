# Exact verification supplement

This directory contains the proof-facing exact computations used in the
manuscript. The symbolic tree inequality, branch-elimination theorem, and
uniform unicyclic estimate are proved for all sizes in `paper/main.tex`; their
finite programs audit identities and the two small tree thresholds. The
decorated-triangle and decorated-even-cycle theorems include exact
computer-assisted components. Odd-cycle programs verify identities and
obstructions in the positive full-support endpoint subclass only, not the
open whole-cycle inequalities or a reduction of all odd cores.

## Complete replay

Use Python 3.10 or newer with NetworkX 3.4.2, as pinned in `requirements.txt`. From this directory run:

```bash
python -m pip install -r requirements.txt
python -X utf8 verify_all.py
```

Assertions must be enabled; do not use `python -O`. The replay runs each
driver in a fresh process, checks theorem-specific output markers, and writes
summaries under `certificates/`. Its last line must be:

```text
PASS_ALL_EXACT_VERIFIERS
```

The archived clean replay used Python 3.10.16 and NetworkX 3.4.2 and took
717.1 seconds. Hardware-dependent variation is expected.

All decisive signs use Python integers, `fractions.Fraction`, or exact
Q(sqrt(2)) arithmetic. No floating-point sign decision is accepted. NetworkX
is used only for canonical graph generation and finite graph audits.

## Primary drivers

| File | Purpose, arithmetic, and checked domain | Expected output |
|---|---|---|
| `verify_all.py` | Runs every row below and records the replay summary. | `PASS_ALL_EXACT_VERIFIERS` |
| `verify_tree_message.py` | Audits beta formulas and the displayed numerator regroupings for counts through 12, 156 plus-shell compensation identities and five exceptional minus-shell multiplicities, 14,640 extreme message multisets, and the residual/root identity on all 20,299 unlabeled rooted trees through 13 vertices. Integer/rational arithmetic. | JSON `PASS`; 20,299 trees; shell counts 156 and 5 |
| `tree_message_core.py` | Checks `R_T <= m A_T`, graph-polynomial norms through size 6, and the exact size-12/13 certificate minima `305/10331` and `47/1720`. It makes no path-extremality claim. | JSON `PASS`; both minima |
| `verify_unicyclic_transfer.py` | Compares direct signed-flow enumeration with the three-state cyclic transfer trace; also checks balanced-power relation completeness and endpoint messages. Separately reconstructs the worked triangle-with-leaf example, including all 6,561 ternary speed labels and its 39 relations. Integer/rational arithmetic. | JSON `PASS`; 8 atlas comparisons; example `rho=31/7` |
| `verify_unicyclic_linear.py` | Audits transfer splitting, bag cones, edge charges, bookkeeping, 161,700 regression triples, and the exact Q(sqrt(2)) threshold comparison. The all-size inequality itself is symbolic. | JSON `PASS`; threshold 27 |
| `verify_triangle_boundary.py` | Reconstructs kernels on 64 spanning monomial triples; enumerates 9,045 twelve-count states and counts 2,134 reduced nine-count states through seven components. Checks the all-size plus/leaf polynomial charts and binomial compensation, and all 24 empty-mask residual states. Rational arithmetic. | JSON `PASS`; 9,045 and 2,134 states; empty-mask residue 24 |
| `verify_triangle_small_atoms.py` | Gives all-size product-Newton/quadratic-shell certificates for genuine-minus total `1 <= M <= 8`, plus an 82,096-state regression through total 12. Checks raw/probability normalization and the unique atom zero orbit. | JSON `PASS`; generalized atom marker; mass `343/512` |
| `verify_triangle_mixed_closure.py` | Primary closure of the six finite mixed residuals. The mask classes contain 250,957, 101,640, and 8,400 labeled states, totaling 360,997, with minima `2773/3920`, `31909/33124`, and `459/392`. Rational arithmetic. | `PASS_TRIANGLE_MIXED_CLOSURE` |
| `verify_triangle_mixed_closure_independent.py` | Independently reconstructs area, slack, and derivatives from ordinary beta moments and the cycle kernel. Audits 729 area/slack states and 3,375 masks against the primary route, checks conditional identities, and evaluates 253,438 representatives in six support classes covering 360,997 labeled states. Checks each support count by nested compositions and the collapsed binomial formula. | `PASS_TRIANGLE_MIXED_CLOSURE_INDEPENDENT`; totals 253,438 and 360,997 |
| `verify_even_cycle.py` | Checks 120 local matrix/scalar normalizations by raw monomial integration (`0 <= a,c <= 7`, all allowed selections), 84 raw atoms, 315 recurrence instances, exceptional pairs/triples and exceptional-followed-by-ordinary blocks. Its 73 all-orthant Newton families have 595 nonzero coefficients; the prior degree bound is `(3,4)`. | `local_basis_and_scalar_normalization_checks=120`; `PASS_EVEN_CYCLE_SHARP_BOUNDARY` |
| `verify_odd_frontier.py` | Checks the odd gauge, 60 diagonal telescoping identities, transition shells, and the exact obstruction `R_1-R_2=274844/2329965`. It proves no open Lorentz condition. | `PASS_ODD_CYCLE_FRONTIER_IDENTITIES` |

## Retained helper modules

Every helper is imported by a primary driver.

| File | Mathematical role |
|---|---|
| `triangle_atom_polynomial.py` | Clears denominators in local triangle atoms and supplies exact sparse coefficient polynomials. |
| `triangle_conditional.py` | Computes Jacobi moments, certified rational radical enclosures, and the one-zero/two-zero conditional bounds. |
| `triangle_derivative.py` | Evaluates selected-coordinate derivative charges for the primary closure. |
| `triangle_derivative_cone.py` | Checks the local exact square-cone derivative inequalities. |
| `triangle_master.py` | Constructs and evaluates the refined master lower bound `P_J`. |
| `triangle_q_transfer.py` | Constructs the sound atom `Q_I` by the transfer-polynomial route. |
| `triangle_q_polynomial.py` | Cross-checks `Q_I` using direct moment derivatives; shares area/slack with the primary route and is not the independent full evaluator. |
| `triangle_symbolic.py` | Implements exact six-variable substitutions and product-Newton transformations. |
| `even_cycle_core.py` | Supplies exact cycle-kernel monomials and normalized Jacobi moments. |
| `markov_shell_core.py` | Implements the diagonal/off-diagonal transition-shell decomposition and a positive-state filter, not a reduction of excluded states. |

`tree_message_core.py` is both a helper for the tree and transfer drivers and
an executable verifier, so it is listed in the primary table.

## Triangle exhaustion

The finite residual arises only after symbolic reductions and analytic tails:

1. multiaffinity reduces arbitrary rooted-tree messages to nine endpoint
   counts (minus, plus, and leaf at each triangle vertex);
2. Boolean summation by parts turns leaves into selected Jacobi coordinates
   and produces the normalized atom, bounded below by `Q_I` for nonempty masks;
3. a product-Newton theorem covers all genuine-minus totals through eight;
4. square and conditional inequalities give six analytic tail thresholds;
5. all remaining nonnegative integer compositions below those thresholds
   form exactly 360,997 labeled states.

| selected mask | labeled states | exact minimum |
|---|---:|---:|
| `100` | 250,957 | `2773/3920` |
| `110` | 101,640 | `31909/33124` |
| `111` | 8,400 | `459/392` |

The primary verifier evaluates all 360,997 labeled states. The independent
verifier evaluates 253,438 representatives in six plus-support classes.
The one-selected class with exactly one positive unselected plus count
has 107,559 representatives and orbit multiplicity two, covering 215,118
labeled states; all other classes have multiplicity one. The reported
`states_evaluated` and `labeled_states_covered` totals distinguish actual
evaluations from symmetry coverage. Neither implementation reads a stored
sign table. The independent sign evaluator does not call
`normalized_quantities`, `phi`, or `psi`: it rebuilds area and cycle charge
from `W(z;x)=prod_edges(1-z*x_i*x_j)-z^3*prod_i(1-x_i^2)` and uses the
pointwise Gamma identity for slack. The two routes share the analytic
reductions, the weak-composition generator, and Python rational arithmetic;
they are independent evaluations of `Q_I`, not independent proofs of the
entire theorem. Imports from the primary route in the second driver serve
cross-checks only.

The exhaustive partition proposition in the paper separates `M=0`, the
empty mask with `M>0`, `1 <= M <= 8` with a nonempty mask, and the six
support classes at `M>=9`. Here `M=sum(a)`, `K=sum(k)`, and `N=M+K`;
these count endpoint types, not off-cycle vertices. For support size `d`
and tail threshold `B`, the finite count is

```text
F_d(B) = sum_{K=d}^{B-10} binom(K-1,d-1) * [binom(B+2-K,3)-binom(11,3)].
```

The six `(d,B,count,multiplicity)` rows are `(3,18,8400,1)`,
`(3,19,14532,1)`, `(2,27,87108,1)`, `(3,20,23694,1)`,
`(2,28,107559,2)`, and `(1,24,12145,1)`. Their unweighted and weighted
totals are 253,438 and 360,997. The masks are fixed to `111`, `110`, or
`100` by simultaneous vertex permutation; these are not counts over all
seven labeled nonempty masks.

The empty mask is not part of the 360,997 states. For `M=sum(a)>0` and
`K=sum(k)`, its strict analytic tail is `4M+K>=9`. The complete complement
is `M=1,K=0..4` (22 canonical states) and `M=2,K=0` (two states).
`verify_arbitrary_plus_minus_jacobi_subcone` checks their exact slacks.
For `M=0`, `verify_plus_leaf_atom_cone` reconstructs eight positive
polynomial charts and the remaining one-dimensional tail. The unique
negative integer atom is `-9/128` at `k=j=(1,1,1)`. The manuscript proves
its all-size binomial compensation using the `211` and singleton layers;
the finite compensation loops in the script are regression checks only.

Equality is checked separately: the generalized atom has
one zero orbit, while reconstruction of the full slack leaves equality only
for the bare triangle.

## Normalization and coefficient completeness

The raw triangle integrals have mass
`Z_a(k)=prod_i integral (1-x)^(a_i+1)*(1+x)^k_i dmu`.
Hats in the paper mean division by this common mass. A predecessor area
therefore carries the factor `(a_i+k_i+1)/(2*k_i-1)`. The normalization
regression checks distinguish a zero atom from the erroneous `127/48`
obtained by omitting that factor. They also check raw atom `3213/4096`,
mass `343/512`, and normalized atom `459/392` at `a=(3,3,3),k=(1,1,1)`.
The even-cycle atom is raw and is divided by the separately defined
`prod_i F_(a_i,c_i)` in its transfer identity. The fixed even-block basis
and the unmarked/marked odd scalars `-2F` and `-2F*lambda` are checked
against raw monomial expansions, explaining why the normalized scalar
Leibniz sum is `(-2)^ell * sum(lambda_i)`. The ordered superblock partition
is proved in the manuscript, using only exceptional-followed-by-ordinary
products, never the reverse order. The retained terminal marker
`PASS_EVEN_CYCLE_SHARP_BOUNDARY` is a compatibility identifier for the
strict coefficient-one inequality; it does not claim optimality.

Newton interpolation uses prior algebraic degree bounds. At fixed minus
counts, clearing the triangle denominators gives degree at most three in
each unselected plus count and four in each selected count. Ordered-chamber
substitutions add the affected bounds; quadratic-shell products use the
corresponding product bounds. The even-cycle cleared matrices have degree
at most `(3,4)`, and degree at most three on the minus-only ray. The paper
displays the cancellation for the selected predecessor term. Complete
tensor grids with these bounds determine the polynomials. Extra vanishing
finite differences are audits, not evidence for the degree bounds.

## Odd-cycle scope

The positive full-support endpoint subclass uses genuine nonnegative integer
bag counts and admissible selected coordinates, with nonempty bags and
entrywise-positive transfer and charge matrices. `positive_state` rejects
empty and exceptional bags; it does not transform them into positive states.
Even-cycle block grouping does not by itself preserve the unit-diagonal
local form, cycle-length penalty, or target odd-cycle comparison. No complete
reduction of arbitrary odd cores is claimed.

The retained odd driver checks the gauge telescope, transition-shell
identities, and the stated nonmonotonicity witness. The exterior-square
identity in the manuscript is proved by algebraic expansion; there is no
separate computational check of that identity in the replay. Neither the
whole-cycle Lorentz conditions nor the missing reduction of excluded states
is certified.

## Generated summaries

`certificates/` contains compact JSON summaries and terminal records created
by `verify_all.py`. The larger `triangle_small_atoms_summary.json` is a
machine-readable coefficient and regression supplement; no verifier reads it
as input. The directory can be deleted and reconstructed by rerunning the
aggregate driver.

Finite graph and tree enumerations are audit layers. Only the explicit
size-12 and size-13 tree minima enter a theorem threshold. No finite atlas is
used to infer a sharp odd-cycle statement, which remains open.
