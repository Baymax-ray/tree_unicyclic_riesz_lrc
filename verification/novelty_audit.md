# Targeted novelty and bibliography audit

Original audit: 26 August 2026. Targeted literature-status update: 3 September 2026.

## Scope

This was a bounded audit of the paper's principal statements only: the rooted-tree deletion-ratio inequality, the refined uniform unicyclic bound, the sharp arbitrarily decorated triangle theorem, and the strict arbitrarily decorated even-cycle theorem. It was not a new open-ended literature search and does not establish priority.

Searches combined exact theorem phrases and structural terms, including `unicyclic lonely runner Riesz product`, `rooted tree deletion ratio Riesz product`, `decorated triangle Jacobi message inequality`, `even cycle Newton certificate transfer matrix`, and searches within the adjacent literatures listed below.

## Primary and authoritative sources checked

- Wills and Cusick for the original view-obstruction/Lonely Runner formulation; Bienia et al. for flows and Lonely Runner; Tao and the Perarnau--Serra survey for modern formulations and known results.
- [Bedert, *Riesz products and the Lonely Runner Conjecture*](https://arxiv.org/abs/2511.16636) for the closest current Riesz-product approach.
- [Goodall, *Graph Polynomials and Tutte--Grothendieck Invariants*](https://arxiv.org/abs/0806.4848) for finite-Fourier, graph-polynomial, flow, and coefficient-norm dictionaries.
- [Kschischang--Frey--Loeliger](https://doi.org/10.1109/18.910572), [Weiss](https://doi.org/10.1162/089976600300015880), and [Chertkov--Chernyak](https://doi.org/10.1103/PhysRevE.73.065102) for tree/single-loop message passing and loop corrections.
- [Goldstein--Reinert](https://doi.org/10.1239/jap/1389370107) for beta Stein identities and [Feinsilver--Schott](https://doi.org/10.1007/s13373-018-0132-2) for Krawtchouk transforms and convolutions.
- [Brändén--Huh](https://doi.org/10.4007/annals.2020.192.3.4) for Lorentzian-polynomial inequalities relevant to the open whole-cycle frontier.

## Result of the audit

No checked source states, or directly implies, any of the following precise results:

1. `R_T <= |T| A_T` for the rooted circuit-message system used here;
2. the refined unicyclic estimate with separate cycle length and branch-excess terms;
3. `rho(H) <= |V(H)|+1` for a triangle with arbitrary rooted-tree components at all three vertices; or
4. `rho(H) < |V(H)|` for an arbitrarily decorated even unicyclic core.

The adjacent sources supply established languages and tools, not these sign theorems. The manuscript therefore claims only its exact statements and avoids a broad "first" or priority claim. The sharp all-unicyclic inequality, extremal classifications, and the general Lonely Runner Conjecture remain explicitly open.

All bibliographic fields used in `paper/references.bib` were checked against publisher, DOI, arXiv, or journal records. Recent preprints are identified as such.

## Targeted update: fourteen-runner preprint

The original audit above was not rerun as an open-ended search. A specific
new-preprint notice triggered a check of the original arXiv abstract and
version-1 introduction for [Jaan Allikvere, *Fourteen lonely runners*](https://arxiv.org/abs/2609.02604v1),
submitted 2 September 2026. The preprint reports a computer-assisted proof
for fourteen runners, equivalently thirteen nonzero speeds after fixing a
stationary runner. Its author, title, submission date, identifier, and
stated scope were verified against that primary record.

The introduction, bibliography, and top-level README now identify this as
a reported preprint result. Its proof and computational artifacts were not
independently audited here. It is not used as a theorem dependency. The
fixed-runner statement neither supplies nor supersedes the four precise
graph-structured deletion-ratio inequalities listed above, which concern
families of unbounded size. No broader priority conclusion is drawn.
