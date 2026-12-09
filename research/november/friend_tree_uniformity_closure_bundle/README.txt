THE FRIEND-TREE EXPONENT: UNIFORM GROWTH AND EFFECTIVE COMPUTATION
Research continuation prepared for Christopher D. Long, November 23, 2026.

MAIN NEW RESULT
Using the prior original-exponent and hybrid-gap theorems, this continuation
proves lambda=mu, where lambda is the supremal newborn mean exponent over
finite environments and mu is the original random friend-tree exponent.
The exact lower search and computable time-block upper search therefore give
a terminating algorithm producing rational enclosures of mu at every requested
positive rational precision. No useful general running-time bound is proved.

THE NEW COMPARISON
One additional leaf at the root of ANY finite inert component has discounted
core-count effect at most 40 W_T(s)/s, uniformly in its old size and shape,
for s>=11/20 and finite horizon T. W_T is the uniform newborn resolvent.
The proof uses an aggregate-transition coupling and an evolving common-core
frontier, and charges entire newborn families born after a core is affected.
Its discrepancy reservoir has unit upward jumps at rate at most n+5/2.
The exact reproduction coefficient is bounded by 19/20 uniformly in degree.
Restoring high-parent input costs at most 40/[s^2(M+1)], independent of the
accumulated component size. This closes the earlier uniformity gap.

ADDITIONAL RESULTS
- The canonical resolvent has a uniform root increment at every s>mu.
- Its exact eliminated-core-ring series has an effective rational product
  tail and a separate finite-burst error bound.
- An explicit constant shift gives a boundary resolvent supersolution for
  any fixed finite bound Q on a predictable root-leaf arrival rate.
- Both infimum and supremum over all such policies have exponent mu.
  Thus every fixed-parent reference and every single such policy has rate mu.
- The exponent has an exact pressure-root characterization and a terminating
  nested rational-interval construction, hence a rational series with a
  prescribed Cauchy error after each completed stage.

WHAT IS STILL OPEN IN THIS WORK
Irrationality and transcendence of the original mu are not proved. No exact
finite polynomial Mellin characteristic equation for mu is asserted. The known
numerical interval is unchanged: [0.5650, 0.5664485422]. There is no new decimal
approximation or practical universal high-precision exponent solver here.
Computability alone supplies neither nonvanishing nor arithmetic height bounds.

REPRODUCE THE NEW EXACT CERTIFICATE
Python 3.10+ is sufficient; the certificate uses only the standard library.
From the extracted bundle directory:

  python3 code/verify_infection_kernel.py

This checks 62 integer degrees using sixteen exact rational occupation weights,
the rational comparisons that cover all larger degrees analytically, and the
absorption ratio 16000/16093<1. No decision uses floating point.
The saved report is reports/infection_kernel_certificate.json.

EXISTING EXACT INERT-GENERATION CALCULATOR
The two additional Python files implement the earlier rational core-ring
kernel and scalar lower-generation calculation, used by the lower search:

  python3 code/inert_growth_kernel.py --check
  python3 code/inert_growth_kernel.py --s 1/2 --generation 2 --core-rings 3 --max-births 4

The small sample does not assert a new exponent bound. The complete finite-profile
upper search is described constructively in the proof and prior notes; it is not
provided here as a ready-to-run efficient numerical solver.

CONTENTS
proofs/          New complete 20-page research note.
source/          Standalone LaTeX source and its four working fragments.
code/            New rational certificate and two prior exact kernel calculators.
reports/         Saved exact certificate output.
audits/          Independent analytical review records and source hashes.
supporting_sources/  An earlier structural exploration preserved for provenance.
prior_sources/   The prior mathematical input fragments used by the closure.
prior_notes/     Complete preceding notes containing those proofs.

The earlier notes explicitly left lambda=mu open. That historical status is
superseded by the new proof; the files are preserved rather than silently edited.
The mathematical inputs are identified in Section 1 of the new note.

BUILD
source/friend_tree_uniformity_closure.tex is self-contained. With a normal
TeX Live installation, run pdflatex twice from source/. The supplied PDF was
rendered and visually checked on every page.

VERIFICATION SCOPE
The finite reproduction certificate is exact rational arithmetic. The coupling,
stochastic comparison, and old theorem dependencies were audited mathematically
by multiple independent review passes, including a cold review. This is not a
proof-assistant formalization or external peer review.

PROVENANCE
The original external existence and lower-bracket inputs are from Can Uzay's
friend-tree-exponent repository, pinned to revision
ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa:
https://github.com/uzay-eth/friend-tree-exponent
The external repository itself is not duplicated in this bundle.

Original model:
P. L. Krapivsky and S. Redner, Emergent Network Modularity (2017),
https://arxiv.org/abs/1706.01514
