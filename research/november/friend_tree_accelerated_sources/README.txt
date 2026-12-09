ACCELERATED NUMERICAL METHODS FOR THE FRIEND-TREE EXPONENT
Research checkpoint, 25 November 2026

Main outcome
------------
The original exponent is now enclosed by
  0.56571431618734078716 <= mu <= 0.56573665484334081447.
This still certifies only four rounded decimal places. The endpoints
having twenty printed decimal places does not give twenty digits of mu.

The cap2 value 0.28119324956268456551 is a certified twenty-place value
of a RESTRICTED physical trigger, not of mu. The nine-node error budget
is a sufficient theorem whose nine global witnesses are still missing.
The IR0 response certificate concerns N/D0, not mu or an unconditionally
identified derivative of mu.

Read friend_tree_accelerated_numerics.pdf for definitions, complete proofs,
source dependencies, limitations, and the actual numerical results.

Repository revisions
--------------------
https://github.com/uzay-eth/friend-tree-exponent/tree/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a
https://github.com/long-mathematics/friend-tree-growth/tree/5bd25a7d506cb64a8444b86334ab531d295f6c78

The Gold2 local verifier outputs, physical stable-age law, signed-kernel
contraction, critical-point connection, original reward floors, and
original host-potential export are inherited source inputs. No fresh
rebuild of the multi-gigabyte Gold2 potential tables is claimed.

Quick exact checks (Python standard library)
-------------------------------------------
Run from this extracted directory, with assertions enabled:
  python3 occupation_composition.py
  python3 nine_node_budget.py
  python3 root_local_certificate.py
  python3 root_only_obstruction.py
  python3 tree_message_check.py
  python3 phase_interpolation.py --evaluate 99/175

The last command evaluates saved exact rational quartics and bounds.
It does not perform a new phase solve.

Phase and coupled-system certificates
------------------------------------
  python3 fixed_core_phase.py
  python3 fixed_core_all_degrees.py
  python3 phase_interpolation.py
  python3 coupled_cap2_certificate.py
  python3 coupled_cap2_certificate.py --trigger

These are standard-library exact-rational computations. The two cap2
checks reconstruct the full two-core responses from the supplied finite
star-function proposals and verify all degree strips and tails. They
take approximately one to two minutes each on the recorded machine.

To regenerate the numerical proposals (requires GMP development headers):
  g++ -O3 -std=c++17 coupled_cap2.cpp -lgmpxx -lgmp -o coupled_cap2
  ./coupled_cap2
  ./coupled_cap2 trigger

Each pilot writes candidates beside the executable. Exact certification
is separate from pilot convergence. The supplied candidates suffice if
only verification is desired.

Certified interaction response around IR0
----------------------------------------
This solver needs a C++17 compiler, but no external C++ numerical library:
  g++ -O3 -std=c++17 ir0_pair_integer.cpp -o ir0_pair_integer
  python3 ir0_response_certificate.py --degree 256 --cap 24 --order 12

The integer program uses guarded unsigned 128-bit arithmetic. The
degree-256 calculation uses approximately half a gigabyte for its pair
arrays. It certifies all omitted degree/core-degree tails. No repository-
local module or downloaded numerical input is needed for this solver;
the displayed small interval containing mu0 is an inherited theorem.

Other programs and files
------------------------
primal_dual_generator.py produces finite proposals using NumPy/SciPy,
then computes exact full-domain defects. Those defects are broad and do
not certify new exponent digits.

root_local_probe.py and ir0_first_interaction.py are optional proposal /
quadrature diagnostics using NumPy/SciPy. Their floating-point numbers
are not the final certificates. The exact root-local certificate and
the exact IR0 response certificate are independent verification steps.

tree_message_check.py certifies a recursive score on all finite trees,
including a geometric bound for the residual error from depth truncation.
Its certified global defect is about 0.372, weaker than the root-only
background's 0.32, and is not a high-precision critical-point witness.
The checker also verifies 1,194 exact original-generator identities.

gold2_joint_reaggregate.py and its proof/receipt are reproduced from the
preceding numerical note. They establish E_lower=3628 and E_upper=9629/2.
They need only the included gold2_original_receipt.json. Their old
Gold-only endpoints are superseded by occupation_composition.json.

The occupation composition authenticates four original numerical inputs
under upstream_occupation: the production receipt, conditioned24 host
export, small-payer receipt and sibling receipt. Their hashes are in the
checker and result. Exact singleton and older-payer floors are read from
the authenticated numerical export. The historical upstream repaired
checker cannot be run unchanged against the later released singleton
README, whose prose hash changed; no hash test is bypassed in this
independent checker. The withdrawn three-reward H3 floor is not used.

LaTeX
-----
Compile friend_tree_accelerated_numerics.tex twice with pdfLaTeX.
Required standard packages: geometry, fontenc, lmodern, amsmath, amssymb,
amsthm, mathtools, booktabs, array, microtype, xcolor, hyperref, fancyhdr.

All .json results give exact rational bounds where those are certified.
Run without Python -O, which would disable exact assertions.
