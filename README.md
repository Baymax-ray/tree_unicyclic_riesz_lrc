# Riesz-product inequalities for tree and unicyclic signed-relation systems

This repository accompanies the manuscript:

> Jiarui Fang, “Riesz-Product Inequalities for Tree and Unicyclic Signed-Relation Systems, with Applications to the Lonely Runner Conjecture” (2026).

## Scope and claim boundary

The paper studies Riesz products whose complete ternary relation system is prescribed by a rooted-tree circuit system or a connected unicyclic graph. This is the ternary slice of an integer relation lattice, not itself a lattice. Its main proved results are:

- a symbolic rooted-tree message inequality `R_T <= |T| A_T`;
- exact branch elimination to a three-state cyclic transfer system;
- the symbolic all-unicyclic estimate
  `rho(H) <= (7/2)|V(H)| - (3/2-sqrt(2))|C(H)| - (5/2)Delta(H)`;
- the computer-assisted exact theorem `rho(H) <= |V(H)|+1` for arbitrary rooted-tree decorations of a triangle, with equality only for the bare triangle; and
- the computer-assisted all-size theorem `rho(H) < |V(H)|` for arbitrary rooted-tree decorations of an even cycle.

Balanced-power constructions turn these graph systems into distinct positive integer speed sets. The resulting Riesz-product certificates prove the Lonely Runner bound for the stated structured families: rooted-tree systems from 25 speeds, all unicyclic systems from 54 speeds, decorated triangles from 30 speeds, and decorated even cycles from 28 speeds.

These are special structured speed families. This repository does **not** prove the general Lonely Runner Conjecture, the sharp all-unicyclic inequality for odd cycles, triangle-lollipop extremality, or path extremality among all rooted trees. The paper ends with exact identities and open whole-cycle Lorentz sufficient conditions for the positive full-support subclass of odd endpoint words. No reduction of all remaining odd cores to this subclass is proved: endpoint states with empty or exceptional bags still require separate arguments.

For context, [Allikvere's *Fourteen lonely runners*, version 1](https://arxiv.org/abs/2609.02604v1), submitted 2 September 2026, reports a computer-assisted proof for fourteen runners (thirteen nonzero speeds). That preprint is not independently certified here and is not an input to this package's proofs; its fixed-runner scope differs from the structured families of unbounded size studied here.

## Repository layout

```text
paper/main.tex                 manuscript source
paper/references.bib           audited bibliography
paper/main.pdf                 compiled manuscript
verification/README.md         verifier-by-verifier documentation
verification/verify_all.py     complete exact replay driver
verification/certificates/     generated exact summaries
verification/novelty_audit.md  bounded principal-result literature audit
LICENSE                        official CC BY 4.0 legal code
CITATION.cff                   citation metadata
MANIFEST.sha256                SHA-256 manifest
```

There are no exploratory notebooks, prompt files, temporary build files, LaTeX auxiliaries, caches, or private absolute paths in the package.

## Compile the paper

Requirements: a current TeX Live distribution with `amsart`, `geometry`, `booktabs`, `xcolor`, and `hyperref`.

From `paper/`:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

An equivalent manual build is:

```bash
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The distributed `main.pdf` was built from a clean source state and checked for unresolved citations, references, and layout warnings.

## Run the exact verification

Requirements: Python 3.10 or newer and NetworkX 3.4.2, pinned in `verification/requirements.txt` for replay.

From `verification/`:

```bash
python -m pip install -r requirements.txt
python -X utf8 verify_all.py
```

The full replay reconstructs all exact quantities. The recorded clean run with
Python 3.10.16 and NetworkX 3.4.2 took 717.1 seconds; runtime varies by host.
Its final line is:

```text
PASS_ALL_EXACT_VERIFIERS
```

The tree and uniform unicyclic theorems are symbolic; their finite programs audit identities, endpoint reductions, and stated small thresholds. The tree proof displays its beta functionals, numerator regroupings, and low-shell compensation. A worked triangle-with-leaf example links integer speeds, signed relations, branch messages, and the transfer trace.

The triangle theorem combines symbolic reductions and analytic tails with exact finite computation. A formal domain partition separates the pure, empty-mask, small-minus, analytic-tail, and finite-residual cases. The primary verifier evaluates 360,997 labeled nonempty-mask residual states; the second evaluates 253,438 representatives covering those same 360,997 states by symmetry, with combinatorial counts checked in two forms. These separately derived rational-arithmetic evaluators reconstruct area, slack, and derivative charges, while sharing the analytic reductions and composition generator. The paper separately proves the empty-mask and plus/leaf branches and specifies the raw/probability normalization.

The even-cycle theorem uses 73 finite families of Newton coefficients with prior algebraic degree bounds to certify whole integer orthants; it is not a bounded scan. The proof includes the local scalar normalization and an ordered cyclic superblock partition. It proves a strict coefficient-one bound without claiming optimality. Odd-frontier programs verify identities and no-go examples only, not the open sufficient conditions or a reduction of all odd cores.

## Citation

Citation metadata are in `CITATION.cff`. A compact BibTeX form is:

```bibtex
@article{Fang2026RieszTreeUnicyclic,
  author = {Jiarui Fang},
  title  = {Riesz-Product Inequalities for Tree and Unicyclic Signed-Relation Systems, with Applications to the Lonely Runner Conjecture},
  year   = {2026}
}
```

## License and attribution

Copyright © 2026 Jiarui Fang. Except where otherwise indicated, the manuscript, verification code, and repository materials are licensed under the [Creative Commons Attribution 4.0 International License](LICENSE) (CC BY 4.0). Attribution should identify Jiarui Fang and the manuscript title above. `LICENSE` contains the official, unmodified legal code obtained from Creative Commons.
