FRIEND-TREE CONJECTURES: EXCEPTIONAL LOCI AND RESOLVENT RETURNS
Research continuation prepared for Christopher D. Long, November 23, 2026.

MAIN STATUS
The original friend-tree equality lambda=mu, arbitrary-precision two-sided
computability of mu, and irrationality/transcendence of mu remain unproved.
The currently used interval remains [0.5650,0.5664485422].
No auxiliary Mellin root in this bundle is identified with mu.

PROVED IN THIS CONTINUATION
- Exact polynomial normal form I_p(s)=B_p(s)+C_p(s)J(s).
- Rational critical roots are exactly rational roots of gcd(C_p,B_p-1).
- For rational p strictly positive on [0,1], the unique critical root is
  effectively computable and its rationality is decidable.
- Positive rational kernels, even with nonnegative polynomial coefficients,
  can have algebraic irrational roots. One explicit root lies in the mu bracket.
- Functional algebraic independence at irrational Mellin parameters.
- An exact Pade remainder and explicit nonzero errors; the simple norm argument
  is insufficient for irrational-parameter specialization.
- Factorial-scale coefficient denominator obstruction in every algebraic degree.
- A stronger return criterion derived directly with uniform resolvents, avoiding
  an invalid supremum/integral swap. Under a gap, fixed-environment exit-resolvent
  mass must grow at least linearly with the parent cutoff.

STILL CONDITIONAL
The conjecture J(a) not in Q(a) at every real algebraic a>-1 is unproved here
when a is irrational. The root-only semigroup cone is a sufficient condition,
not an invariant cone already established. Uniformity in the parent cutoff
is still missing. No finite polynomial Mellin reduction for mu is available.

CONTENTS
proofs/ : the complete new research note.
source/ : standalone LaTeX source plus the three working fragments.
code/   : exact finite-class calculator and symbolic checkers.
reports/: complete exact-arithmetic certificates and check reports.
prior_notes/ : the preceding research notes used as mathematical inputs.

REPRODUCE THE FINITE-CLASS CALCULATOR
Requires Python 3.10+ and SymPy. Coefficients are in ascending powers of x.
From the extracted bundle directory:

  python code/mellin_polynomial_roots.py --output finite_class_report.json
  python code/mellin_polynomial_roots.py '["2","1"]'
  python code/mellin_polynomial_roots.py '["49/20","-49/20","2","1"]' --epsilon 1/100000000

The first command runs all four examples and saves full certificates.
They distinguish rational, algebraic irrational, and irrational with
algebraicity not established by this work. All endpoint decisions use exact
fractions, exponential-series bounds, and polynomial arithmetic.
This is a solver for the explicitly stated finite Mellin class, not for mu.

SYMBOLIC CHECKERS
Run each Python checker with --help for its output options:

  python code/check_mellin_exceptional_locus.py --help
  python code/check_mellin_pade.py --help

Saved results: 182 exact normal-form/counterexample checks, 148 Pade checks,
and 20 finite-class demonstration checks passed. The all-state and asymptotic
claims rely on the proofs in the note, not on finite sampling. This bundle
does not claim a proof-assistant formalization.

BUILD THE PAPER
The source/friend_tree_conjecture_continuation.tex file is standalone.
With a normal TeX Live installation, run pdflatex twice from source/.
The working fragments are included for revision but are not required to
compile the assembled main source. The supplied PDF has been rendered and
visually checked on every page.

PROVENANCE
The external certificate used by the preceding notes is pinned to Can Uzay's
friend-tree-exponent repository, revision
ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa.
The external repository itself is not copied into this bundle.
Primary mathematical literature is cited in the proof note.
