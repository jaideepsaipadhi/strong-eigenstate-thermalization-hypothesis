# Clifford strong-ETH code (session 2026-12-11)

These are working scripts copied from the session's scratch directories. Many of them `exec` sibling files
by absolute path (`/tmp/cl/...`, `/tmp/cc/...`). To rerun them, copy this folder to `/tmp/cl` (and `cart.c`,
`bridge.py` to `/tmp/cc`) or edit the paths.

Key files:
* `qca.c`, `qcan.c`: fast C scanners for commutation sequences / commuting-orbit flags (any cell size).
* `cert.py`: exact Cartier-operator automaton for radius-1 two-qubit-cell circuits.
* `certr.py`: general-radius ray-Cartier closure. `lazy.py`, `lazy2.py`: lazy closure + certified clique search.
* `cart.c`, `bridge.py`: C implementation of the closure (handles ~10⁶ states).
* `gen_qca.py`, `cert2.py`, `gen.py`: general Clifford QCA tools; `stab.py`, `phase*.py`: stim stabilizer
  ring constructions (eigenstate violations, doubling lemma).
* `kern*.py`, `crit.py`, `cw.py`, `lemB.py`, `deriv.py`: Cartier criterion, log-derivative lemma, Chevalley–Warning core.
* `fix.py`, `half*.py`, `coset.py`, `cosetlib.py`, `pattern.py`, `allcos.py`, `tail2.py`: typical-eigenbasis analysis.
* `hunt*.py`, `climb.py`, `search_cert*.py`, `k5.py`, `k6*.py`, `k7*.py`, `gaps.py`, `gapchk.py`, `w6ring.py`, `zij.py`:
  circuit search and certification of the window-2 (V_a/V_b) and window-5 (4-layer) results.
* `circuits/`: stim conjugation tables of the 4-layer window-5 circuit and of depth-6 test circuits.
* `session_scratch_scar_program/`: scratch scripts from the earlier SDKIM / odd-ring part of the session.

Dependencies: numpy, scipy, sympy, networkx, cvxpy (Clarabel), stim.
