# Exact verification supplement

This directory contains the proof-facing exact computations used in the
manuscript. The symbolic tree inequality, branch-elimination theorem, and
uniform unicyclic estimate are proved for all sizes in `paper/main.tex`; their
finite programs audit identities and the two small tree thresholds. The
decorated-triangle and decorated-even-cycle theorems include exact
computer-assisted components. Odd-cycle programs verify reductions and
obstructions only, not the open whole-cycle inequalities.

## Complete replay

Use Python 3.10 or newer with NetworkX 3.4 or newer. From this directory run:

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
782.3 seconds. Hardware-dependent variation is expected.

All decisive signs use Python integers, `fractions.Fraction`, or exact
Q(sqrt(2)) arithmetic. No floating-point sign decision is accepted. NetworkX
is used only for canonical graph generation and finite graph audits.

## Primary drivers

| File | Purpose, arithmetic, and checked domain | Expected output |
|---|---|---|
| `verify_all.py` | Runs every row below and records the replay summary. | `PASS_ALL_EXACT_VERIFIERS` |
| `verify_tree_message.py` | Audits beta formulas, 14,640 extreme message multisets, and the residual/root identity on all 20,299 unlabeled rooted trees through 13 vertices. Integer/rational arithmetic. | JSON `PASS`; 20,299 trees |
| `tree_message_core.py` | Checks `R_T <= m A_T`, graph-polynomial norms through size 6, and the exact size-12/13 certificate minima `305/10331` and `47/1720`. It makes no path-extremality claim. | JSON `PASS`; both minima |
| `verify_unicyclic_transfer.py` | Compares direct signed-flow enumeration with the three-state cyclic transfer trace; also checks balanced-power relation completeness and endpoint messages. Integer/rational arithmetic. | JSON `PASS`; 8 direct-flow comparisons |
| `verify_unicyclic_linear.py` | Audits transfer splitting, bag cones, edge charges, bookkeeping, 161,700 regression triples, and the exact Q(sqrt(2)) threshold comparison. The all-size inequality itself is symbolic. | JSON `PASS`; threshold 27 |
| `verify_triangle_boundary.py` | Reconstructs the triangle kernels on 64 spanning monomial triples and enumerates 9,045 canonical endpoint states through seven components, including all eight paper minima. Rational arithmetic. | JSON `PASS`; 9,045 states |
| `verify_triangle_small_atoms.py` | Gives all-size product-Newton certificates for genuine-minus total `1 <= M <= 8`, plus an 82,096-state regression through total 12; identifies the unique atom zero orbit. | JSON `PASS`; generalized atom marker |
| `verify_triangle_mixed_closure.py` | Primary closure of the six finite mixed residuals. The mask classes contain 250,957, 101,640, and 8,400 labeled states, totaling 360,997, with minima `2773/3920`, `31909/33124`, and `459/392`. Rational arithmetic. | `PASS_TRIANGLE_MIXED_CLOSURE` |
| `verify_triangle_mixed_closure_independent.py` | Independently rederives the atom from raw Jacobi moments, proves the one-zero/two-zero identities, and enumerates six support classes whose orbit multiplicities total 360,997. | `PASS_TRIANGLE_MIXED_CLOSURE_INDEPENDENT` |
| `verify_even_cycle.py` | Checks local atoms, recurrences, exceptional pairs/triples, and 73 all-orthant product-Newton families with 595 nonzero coefficients. This is not a bounded scan. | `PASS_EVEN_CYCLE_SHARP_BOUNDARY` |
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
| `triangle_q_polynomial.py` | Independently evaluates `Q_I` from raw normalized Jacobi moments. |
| `triangle_symbolic.py` | Implements exact six-variable substitutions and product-Newton transformations. |
| `even_cycle_core.py` | Supplies exact cycle-kernel monomials and normalized Jacobi moments. |
| `markov_shell_core.py` | Implements the diagonal/off-diagonal transition-shell decomposition. |

`tree_message_core.py` is both a helper for the tree and transfer drivers and
an executable verifier, so it is listed in the primary table.

## Triangle exhaustion

The finite residual arises only after symbolic reductions and analytic tails:

1. multiaffinity reduces arbitrary rooted-tree messages to nine endpoint
   counts (minus, plus, and leaf at each triangle vertex);
2. Boolean summation by parts turns leaves into selected Jacobi coordinates
   and reduces the target to the exact atom `Q_I`;
3. a product-Newton theorem covers all genuine-minus totals through eight;
4. square and conditional inequalities give six analytic tail thresholds;
5. all remaining nonnegative integer compositions below those thresholds
   form exactly 360,997 labeled states.

| selected mask | labeled states | exact minimum |
|---|---:|---:|
| `100` | 250,957 | `2773/3920` |
| `110` | 101,640 | `31909/33124` |
| `111` | 8,400 | `459/392` |

The independent verifier partitions the same domain into six plus-support
classes before applying orbit multiplicities. Neither implementation reads a
stored sign table. Equality is checked separately: the generalized atom has
one zero orbit, while reconstruction of the full slack leaves equality only
for the bare triangle.

## Generated summaries

`certificates/` contains compact JSON summaries and terminal records created
by `verify_all.py`. The larger `triangle_small_atoms_summary.json` is a
machine-readable coefficient and regression supplement; no verifier reads it
as input. The directory can be deleted and reconstructed by rerunning the
aggregate driver.

Finite graph and tree enumerations are audit layers. Only the explicit
size-12 and size-13 tree minima enter a theorem threshold. No finite atlas is
used to infer a sharp odd-cycle statement, which remains open.
