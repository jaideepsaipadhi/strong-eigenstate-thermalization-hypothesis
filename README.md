# Strong eigenstate thermalization in kicked Ising and Clifford circuits

Jaideep Sai Padhi (Purdue University) and Prince Anand (independent researcher).

This repository holds four papers on strong eigenstate thermalization: the claim that every eigenvector of a chaotic local evolution gives every local observable its thermal value. It also holds the code that checks the computational steps in those papers.

## The papers

| | Paper | Main result | Pages |
|---|---|---|---|
| A | [Strong eigenstate thermalization fails in chaotic local circuits](papers/A_strong_eth_fails/strong_eth_fails.pdf) | Every circuit of CZ gates and identical single-qubit gates, including the self-dual kicked Ising chain, has exact nonthermal eigenvectors on every even ring. A two-step circuit has one with a simple eigenvalue and \|⟨Z₀⟩\| = √7/4. Circuits with such scars are rare: they form a proper algebraic set for every ring size. | 22 |
| B | [What thermalizes in the self-dual kicked Ising chain](papers/B_kicked_ising/kicked_ising_thermalization.pdf) | Which observables thermalize at every field. X₀, Z₀Z₁ and Y₀Y₁ always do. Nonthermal two-site observables come from scars. For Z₀: bounds for every eigenvector and for invariant states, and continuity near h = π/4. | 8 |
| C | [Translation-invariant Clifford circuits are never uniquely ergodic](papers/C_clifford_automata/clifford_automata.pdf) | Every translation-invariant Clifford circuit, in any dimension and for any prime local dimension, has a nonthermal local observable. Also how to decide a single observable, with a proof of thermalization for every full-degree base cycle in every degree. | 12 |
| D | [Which observables thermalize in the Clifford kicked Ising chain](papers/D_classification/clifford_kim_classification.pdf) | A complete decision procedure at h = π/4. Each Pauli string either thermalizes or has an invariant state with \|ω(P)\| = 4^(−j). | 7 |

Run `./build.sh` to rebuild the PDFs. It needs pdflatex with TikZ.

## Checks of the computational steps

Every numerical or computer-assisted claim in the papers points to a script in `code/robust/`. Each script runs on its own with `python3` (NumPy, SciPy, SymPy, and `stim` for the Clifford witness); the ones that take arguments print the arguments used in the papers when run without them.

| Claim | Paper | Script |
|---|---|---|
| No conservation laws of range at most 6 | A, Thm 3.34 | `lcq_inf.py`, `lcq_inf2.py`, `lcq_fast.py` |
| Scars are non-generic: certificate at L = 4 | A, Thm 3.38 | `witness.py`, `witnessL.py`, `twostep.py` |
| Window minimum δ (numerical only) | A, after Thm 3.39 | `window.py` |
| Clifford witness: no product scar for any even L ≥ 6 | A, Thm 3.41 | `clifford_witness_check.py` |
| XYZ product eigenstate | A, Remark 3.46 | `xyz_product_eigenstate_check.py` |
| Rank-one certificate λ(h) (symbolic proof) | B, Appendix B | `rank1_certificate_symbolic.py`, `rank1_certificate_check.py` |
| Entangled scars of bond dimension 2 and 4 | B, Thm 3.4, Appendix A | `scar_mps_check.py` |
| Cluster stabilizer scar at h = π/4 | B, Prop 3.6 | `cluster_scar_check.py` |
| Idempotent cliques for traces of degree ≤ 5 | C, Thm 4.1 | `idem_all.py` (output `idem_all.out`, `idem_D5.out`) |
| Full-degree cycles: edge clique, all-or-nothing degree | C, Thm 4.2 | `full_degree_check.py` |
| Kicked Ising example and square-lattice example | C, Sec 3 | `clifford_example_check.py`, `square_lattice_example_check.py` |

`papers/REFEREE_LOG.md` records the final hostile check of each paper. It lists what was verified, the errors that were fixed, and the steps that still rest on numerics.

## Formal verification in Lean

Prince Anand has formalized the main theorems of all four papers in Lean 4 (version 4.35.0, with Mathlib): [princeanand099/eigenstate](https://github.com/princeanand099/eigenstate), commit `692baf8`. The headline statements are locked in a separate file and checked against the proofs with `lake comparator`. The proofs use only the three standard axioms of Lean, and both the Lean kernel and nanoda accept them. Each paper has a section "Formal verification" listing exactly which of its theorems are covered:

| Paper | Formalized |
|---|---|
| A | Thms 3.12, 3.14, 3.21, 3.33; the ring statements of Cor 3.5; the second statement of Thm 3.24 |
| B | Ring bounds of Thms 3.2 and 4.2; Thms 5.1, 5.3, 6.1, 6.2 |
| C | The theorem in the introduction (item 3 for qubits): Thms 3.5, 3.7, 3.8, 3.13 and Cor 3.14 |
| D | Thm 3.1 and Cor 3.2 |

The newest results (Paper A, Thm 3.41; Paper C, Thm 4.2), the computer-certified cliques (C, Thm 4.1) and the other scar constructions are not yet formalized.

## What is still open

- **Z₀ at generic field.** Whether Z₀ thermalizes in the kicked Ising chain at generic h (Paper B, Section 7).
- **The idempotent-clique conjecture.** It is proved here for traces of degree at most 5, and in every degree for base cycles of full degree (Paper C, Theorem 4.2 and Conjecture 4.3). Open: lower-degree cycles for traces of degree at least 6.

## Layout

- `papers/`: the four papers (.tex and .pdf) and the referee log.
- `code/`: computations. `code/robust/` holds the scripts cited in the papers.
- `notes/`: working notes, including Prince Anand's notes that the papers cite.
- `results/`: numerical data from exploratory runs.
- `archive/`: earlier drafts (`paper`, `paper1` to `paper6`) and the old working log. The four papers replace them.

## Use of AI

The proofs were developed with Claude (Anthropic), Neon and Helium, large language models. Each paper's statement on the use of AI gives the details.
