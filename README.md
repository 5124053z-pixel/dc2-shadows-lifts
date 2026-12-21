# Structure of the known counterexamples to the Dixmier conjecture for A₂

Archived on Zenodo: [doi:10.5281/zenodo.25481374](https://doi.org/10.5281/zenodo.25481374) (all versions).

Paper and verification scripts: *Structure of the known counterexamples to the Dixmier conjecture
for A₂: shadows, graph lifts and moduli* (47 pages, `paper/dc2-shadows-lifts-moduli.pdf`; LaTeX
source `paper/main.tex` with the section files).

The paper studies the two explicitly known families of non-surjective endomorphisms of the second
Weyl algebra A₂ (North: Airy-type pairs, containing Kiselev's endomorphism; South: rational
Legendrian curves) through their *shadows*, the maps induced on the centre after reduction modulo
primes.

- **Theorem A.** Shadows: p-th powers of the generators are the Frobenius twists of the classical
  components (North, fixed normalization; South, data over a number field).
- **Theorem B.** For a Keller map h of the plane that is not an automorphism, the endomorphism
  φ_h of A₂ is not a composition of automorphisms and North and South elements.
- **Theorem C.** North family: classical map exists ⇔ endomorphism exists, with the same data.
- **Theorem D.** Multiplicity-one lifts (Kanel-Belov–Fedorov) of the graphs of the classical
  North and South maps.
- **Theorem E.** Moduli of North elements (g′(0) ≠ 0, non-degenerate data): dimension d − 1; for
  d = 2 under a hypothesis checked in one case.
- **Theorem F.** Coprime orders exclude multiplicity-one lifts (conditional, see the paper).
- A conjectured leaf criterion, an outline for the case (3,2), and a list of open questions.

## Status

Written proofs, not formalized, not refereed by a human expert. The conditional points (cited
analytic input, an identity of Kanel-Belov–Fedorov not written out, one hypothesis for d = 2, the
outline for (3,2)) are listed in Section 1 of the paper. The text was read section by section by
independent AI systems, and their corrections are incorporated. Developed with the assistance of
Claude (Anthropic).

## Scripts

Python with sympy and python-flint (numpy for `utest.py`).

- `scripts/classical_lift.py` — classical lift of the fold pairs (from the repository of the
  first paper, included here because it is used by the scripts below).
- `scripts/dpow.py`, `scripts/dpow2.py` — p-th power of the fourth component (Remark after
  Theorem north4). They need `dump_1_0.pkl`, produced by `python scripts/dc2/gen.py 1 0 --dump`
  of [commutator-one-pairs](https://github.com/5124053z-pixel/commutator-one-pairs) (run it in
  `scripts/`); then `python -I dpow.py 7`.
- `scripts/utest.py` — statement (U) in Step 3 of Theorem north4: `python utest.py p s c2 [c3 ...]`.
- `scripts/checks/` — symbolic checks of the two scalar identities in Steps 3–4 of Theorem
  southexact (`gauge_check.py`, `projective_check.py`), the one-variable p-curvature computation
  behind Lemma noresidue (`toy_residue.py`), and the restriction to D′ in Hypothesis Dprime2 for
  the class t = 0 (`north_dprime.py v`).

## Licence

Paper (`paper/`): CC BY 4.0 (`LICENSE-PAPER`). Scripts (`scripts/`): MIT (`LICENSE`).
