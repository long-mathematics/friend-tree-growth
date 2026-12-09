THE FRIEND-TREE EXPONENT: ARITHMETIC TRANSFER AND LOCAL NONVANISHING
Research continuation prepared for Christopher D. Long, November 23, 2026.

STATUS
This continuation proves exact elimination, primitive denominator, and
local rational-telescope nonvanishing statements for the actual friend-tree
kernel. It does NOT prove irrationality or transcendence of the exponent.
The missing result is a signed critical witness whose nonzero specialized
value is smaller than the reciprocal of a valid denominator clearer.
The numerical enclosure [0.5650, 0.5664485422] is unchanged.

MAIN RESULTS
1. At a finite population cutoff, the actual core-ring kernel factors as
   Q_N=A_N^{-1}B_N. With the correct killed reward h_N=A_N^{-1}C,
   V_{s,N}=(sI-G_N)^{-1}C. Waiting poles cancel; only simple poles
   -n+1/d remain in the inert model. There is an explicit polynomial
   denominator of quadratic degree and a universal integer clearer.
2. If V_t <= a_t C is certified for 0<t<s, the population truncation error
   is at most a_t C(y) product_{n=n0}^N (n+t)/(n+s). This is an effective
   supercritical computation bound, not a critical small-form estimate.
3. For B(n+p/q,J+1), the exact reduced numerator is
   q^{J+1} times the part of J! supported on primes dividing q.
   The least common denominator of the initial beta segment is exactly
   the lcm of p+qn, ..., p+q(n+J). Actual newborn null/promotion entries
   have separate exact primitive denominator formulas.
4. Primitive beta and row-tail denominator growth is exp(kappa_q J+O(log J)),
   where kappa_q=log q+sum_{ell|q} log(ell)/(ell-1). The raw positive row
   tail decreases only polynomially and its reduced numerator diverges.
5. For delta_A R(z)=R(z)-(z+1)/(z+A+1) R(z+1), A>1, the actual newborn
   amplitude 1/(z+2) has no rational telescoping certificate, while the
   total row amplitude 1 is exact. The two outcome classes are opposite
   nonzero classes. This is formal nonvanishing, not evaluated irrationality.
6. Direct finite-population determinants do not identify the exponent.
   The waiting kernel is outside every finite Schatten class on diagonal
   weighted coordinate Hilbert spaces. All fixed-order regularized cutoff
   determinants tend to zero at every s>0. After null-loop removal, any
   compact coordinate realization is quasinilpotent. The note supplies
   actual tiny rational determinants and their exact inadequate arithmetic
   scale, rather than relying on an oversized chosen denominator.
7. The original free-tree mean has the exact scalar representation
   integral exp(-s t) F(t)dt = sum_{n>=2}(n-1) E[C_n] B(s+2,n-1).
   Its abscissa is mu; no holonomic recurrence or finite equation is assumed.

REPRODUCE THE EXACT CHECKS
Python 3.10+ and the standard library are sufficient. From this directory:

  python3 code/check_arithmetic_transfer.py

The driver includes 50,722 primitive-arithmetic checks across 148 rational
discounts, exact determinant fractions, and independent finite matrix/rate
checks. The beta-kernel and continuous-time representations are compared
through population six at four rational discounts, across 6,444 entries.
Negative controls detect using the uncut reward at a population cutoff.
The finite checks do not replace the general proofs.

CONTENTS
proofs/          The new 23-page note.
source/          Standalone LaTeX and four proof fragments.
code/            Complete standard-library checker and its local dependencies.
reports/         Exact combined checker output.
audits/          Independent mathematical reviews and visual QA records.
research_inputs/ The two supplied EIT manuscripts used for the scope comparison.
prior_work/      The complete preceding uniformity/computability dependency bundle.

BUILD
The standalone source/friend_tree_arithmetic_transfer.tex can be compiled
twice with a standard pdflatex installation. The delivered PDF was rendered
and visually inspected on every page.

ARITHMETIC CAUTIONS THAT AFFECT THE NEXT PROOF
The progression LCD is a PRE-NEIGHBOR-CHOICE statement; complete entries
have additional degree factors. The finite-resolvent denominator is only
a sufficient universal clearer, not a primitive lower bound. The inert
pressure is not equated with the free-seed pressure away from criticality.
The full tagged environment retains the original stub when the tag moves.
Formal nonexactness of one amplitude does not establish irrationality of
its sum or of the critical exponent. A valid continuation must preserve
the branching information and prove the signed critical witness estimate.

PROVENANCE
The original model is Krapivsky and Redner (2017):
https://arxiv.org/abs/1706.01514
The original existence/bracket inputs were previously pinned to Can Uzay's
friend-tree-exponent repository at revision
ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa:
https://github.com/uzay-eth/friend-tree-exponent
That external repository is not duplicated here.
The symbolic-summation context is Chen, Huang, Kauers and Li (2015):
https://arxiv.org/abs/1501.04668
The elementary beta arithmetic identities may have antecedents; no claim
of literature priority is made. The contribution here is their exact
application to this kernel and the model-specific transfer analysis.

VERIFICATION SCOPE
The written results have undergone independent mathematical reviews and
exact finite cross-checks. They are not a proof-assistant formalization or
external peer review. Irrationality and transcendence of mu remain open
in this research program.
