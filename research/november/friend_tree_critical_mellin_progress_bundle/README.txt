FRIEND-TREE IRRATIONALITY: CRITICAL NORMALIZATION AND ACCELERATED MELLIN FORMS
Research continuation prepared for Christopher D. Long, November 23, 2026.

STATUS
Irrationality and transcendence of the friend-tree exponent mu remain
unproved. The enclosure [0.5650,0.5664485422] is unchanged. This note
provides new proved global normalization and local arithmetic constructions,
and states exactly which implications are still missing.

NEW GLOBAL CONSTRUCTION
Using the previously established mean exponent and computability results,
we construct computable nondecreasing integer weights w(n)=n^{o(1)} with
effective subpower envelopes. Their weighted core-count resolvent is
finite and effectively computable for s>mu and diverges at s=mu.
Normalization produces a strictly positive h with Gh=mu h. The Doob
process has total proper-birth rate N-1/D_root+mu, so is nonexplosive;
this proves E[e^{-mu t}h(Y_t)]=h(y), not just a formal generator identity.

The exact core-ring boundary is
  h(y)-Q_mu h(y)=h(y) P_y^h(T_core=infinity).
The probability on the right is not proved zero. Finite normalized
defects are nonzero, rational at rational s, and tend to zero at mu,
but their reciprocal denominators and polynomial lower scale do not
prove irrationality. No effective limit or uniqueness of h is claimed.

NEW LOCAL ARITHMETIC CONSTRUCTION
For a=s+1, the actual newborn Mellin term is U(s)=1-a psi_1(a+1).
Explicit rational forms satisfy
  A_n(a) psi_1(a+1)-B_n(a)=(-1)^n I_n(a),   I_n(a)>0.
Their positive double integral has exact nth-root decay
  rho=(5 sqrt(5)-11)/2,
and the rational-approximation error has nth-root decay rho^2.
The note proves an explicit three-term recurrence, a differential
equation, and a rational two-variable period with slit-plane continuation.
At rational a the coefficient series are G-functions.

The explicit clearer is D_n=q^n(n!)_[q] T_n^2 for a=r/q reduced.
It is not asserted primitive for the final sums. On specified odd-prime
power subsequences the denominator of A_n is exactly q^n(n!)_[q].
The displayed clearer cannot beat the remainder for any rational
candidate in the current exponent interval (such candidates have q>=23).
This does not exclude other forms, subsequences, or arithmetic holonomy.

EXACT ORIGINAL-MODEL COEFFICIENTS
Enumeration through population 14 gives twelve actual core-count
increments. Their Hankel/localizing matrices produce a positive rational
Pade function. A concrete positive rational atomic/beta construction
matches the full actual prefix while having any specified rational
growth exponent theta in (0,1), including 13/23. These are comparison
sequences, not asserted to follow the actual transition rules.
A reachable P6 calculation disproves an all-state concavity shortcut.

REPRODUCTION
Python 3.10+ and the standard library suffice. From this extracted root:

  python3 code/exact_free_tree_means.py --max-n 14
  python3 code/check_accelerated_mellin.py
  python3 code/check_critical_moment_witnesses.py

The moment checker reads the included exact input under code/tmp and
writes its reports there by default. Supplied reference reports are in
reports/. The Mellin checker performs 37,832 exact checks, including
2,080 recurrence identities and a 594-point universal-polynomial
interpolation certificate with explicit degree bounds. An independent
symbolic audit also obtained the zero telescoper polynomial.

BUILD
Compile source/friend_tree_critical_mellin_progress.tex twice with a
standard pdflatex installation. The delivered 23-page PDF was rendered
and visually inspected on every page, with no remaining warnings.

CONTENTS
proofs/     Complete new note.
source/     Standalone LaTeX and three proof fragments.
code/       Exact checkers, original-model enumerator, local dependency/input.
reports/    Exact arithmetic outputs and rational comparison measure.
audits/     Independent mathematical reviews and visual QA records.
prior_work/ Complete earlier arithmetic-transfer bundle, itself including
            the uniform-growth/computability dependencies and EIT inputs.

SCOPE OF VERIFICATION
All-parameter assertions rest on the written proofs. Finite exact checks
do not prove asymptotic claims. The new analytic theorem explicitly uses
the earlier working results, not a fresh independent proof of every
dependency. These reviews are not external peer review or proof-assistant
formalization. A critical period relation and an adequate arithmetic
specialization theorem remain outstanding.

PRIMARY REFERENCES
Krapivsky-Redner: https://arxiv.org/abs/1706.01514
Original exponent/bracket repository, previously pinned revision
ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa:
https://github.com/uzay-eth/friend-tree-exponent
Calegari-Dimitrov-Tang: https://math.uchicago.edu/~fcale/papers/L2chi.pdf
The external repository is referenced, not duplicated.
No claim of literature priority is made for the generalized classical
hypergeometric constructions; the note proves the identities it uses
and applies them to this actual kernel period.
