# Structure of counterexamples to the Dixmier conjecture for A₂

Archived on Zenodo: [doi:10.5281/zenodo.25481374](https://doi.org/10.5281/zenodo.25481374) (all versions).

Paper and verification scripts: *Structure of counterexamples to the Dixmier conjecture for A₂:
shadows, graph lifts and moduli*, version 2 (75 pages, `paper/dc2-shadows-lifts-moduli.pdf`; LaTeX
source `paper/main.tex` with the section files). Version 1 (47 pages, release v1.0.0) had the title
*Structure of the known counterexamples to the Dixmier conjecture for A₂: shadows, graph lifts and
moduli*.

The paper studies two explicit families of non-surjective endomorphisms of the second Weyl algebra
A₂ (North: Airy-type pairs, containing Kiselev's endomorphism; South: rational Legendrian curves)
through their *shadows*, the maps induced on the centre after reduction modulo primes, and
constructs a third family (cyclic lifts).

- **Theorem A.** Shadows: p-th powers of the generators are the Frobenius twists of the classical
  components (North, fixed normalization; South, data over a number field).
- **Theorem B.** For a Keller map h of the plane that is not an automorphism, the endomorphism
  φ_h of A₂ is not a composition of automorphisms, North elements, South elements and cyclic lifts.
  With formulas from an unrefereed manuscript of Kiselev, his family of index 4 can be added.
- **Theorem C.** North family: classical map exists ⇔ endomorphism exists, with the same data.
- **Theorem D.** Multiplicity-one lifts (Kanel-Belov–Fedorov) of the graphs of the classical
  North and South maps.
- **Theorem E.** Classification of North elements up to automorphisms on both sides; dimension d − 1.
- **Theorem F.** Coprime orders exclude multiplicity-one lifts, under the hypotheses in the paper.
- **Theorem G.** Classification of South elements.
- **Theorem H.** For every k ≥ 2 an endomorphism of index 6k over ℚ that is not a composition of
  automorphisms, North and South elements, nor of two non-automorphisms; classification of this family.
- A conjectured leaf criterion and a list of open questions.

## Status

Written proofs, not formalized, not refereed by a human expert. The results of others that are used
(published theorems of Cotti–Guzzetti–Masoero, lemmas from a preprint of Kanel-Belov–Fedorov, a
working manuscript of Kiselev) are listed in Section 1 of the paper. The text was read by AI
systems, and their corrections are incorporated. Developed with the assistance of Claude (Anthropic)
and Codex (OpenAI).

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
  behind Lemma noresidue (`toy_residue.py`), and the restriction to D′ for the class t = 0
  (`north_dprime.py v`; a hypothesis of version 1 that is no longer needed).

New in version 2 (each takes about a minute or less; run inside its folder):

- `scripts/v2/north/check_north.py` — invariants and normal forms of North elements (Theorem E).
- `scripts/v2/south/check_math.py` — classification of South elements (Theorem G).
- `scripts/v2/cyclic/check_formulas.py`, `check_pbw.py 2`, `check_pbw.py 3 --short` — the cyclic
  lifts φ_k: formulas for symbolic k, exact commutators for k = 2, partial check for k = 3 (Theorem H).
- `scripts/v2/cyclic-class/check.py` — classification of cyclic lifts and the cube class.
- `scripts/v2/moving/check_moving.py` — Kiselev's moving family over r = 0 (Lemma 14.1).
- `scripts/v2/lift/test_central49.py`, `test_step2.py` — central identities used for Theorem F and
  for the fourth component of the North shadow.

## Licence

Paper (`paper/`): CC BY 4.0 (`LICENSE-PAPER`). Scripts (`scripts/`): MIT (`LICENSE`).
