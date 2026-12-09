FRIEND-TREE EXPONENT: ARITHMETIC PROGRESS
Working research note, 25 November 2026
Prepared for Christopher D. Long

STATUS
No proof of irrationality or transcendence of the original exponent mu
is claimed. The note derives a convergent physical-trigger factorial
series, an extended prime-valuation theorem, an obstruction to its
positive-truncation small-integer argument, differential transcendence
of the actual trigger, and an exact local signed recurrence at z=2 with a
finite-population and small-time defect expansion back to z=0.
Upstream analytic inputs and their revisions are
explicitly recorded in the note.

MAIN FILES
friend_tree_arithmetic_progress.pdf   Complete research note and proofs
friend_tree_arithmetic_progress.tex   Main LaTeX source
factorial_section.tex                Positive series and Hankel obstruction
denominator_section.tex              Extended prime band and denominator growth
functional_section.tex               Differential transcendence of the trigger
integer_tilt_section.tex             Exact signed z=2 local recurrence
prime_section.tex                    Prime-square residues and counterexample

REPRODUCING THE EXACT FINITE CHECKS
Use Python 3.9 or later, with standard library only. Do not use -O.
From this directory run:

python3 friend_tree_arithmetic_checks.py --output arithmetic_checks.json
python3 integer_tilt_checks.py --output integer_tilt_checkdata.json

The first program reconstructs the full marked-fringe generator through
derivative order eight. It also uses the published higher derivatives
in prime_checkdata.json for two rational-specialization checks. The
source/independent-computation distinction is recorded in the report.
The singular-star modular check tests only the local leading-pole
calculation. The all-prime theorem is established by the proof, not by
finite numerical checks.

The second program enumerates the original friend-tree process through
population 11 and compares entire signed stock vectors, then computes
the local recurrence through population 60 and verifies the scalar
resolvent expansion through generator order 12. It also checks 870
first-derivative defect identities and 188 higher-defect vanishings.
It does not evaluate mu.

BUILDING THE NOTE
Run pdflatex twice in this directory:

pdflatex -interaction=nonstopmode -halt-on-error friend_tree_arithmetic_progress.tex
pdflatex -interaction=nonstopmode -halt-on-error friend_tree_arithmetic_progress.tex

The supplied PDF was rendered and inspected. The calculations are exact
finite checks and mathematical derivations; they are not a formal
proof-assistant verification of the complete upstream project.

UPSTREAM REVISIONS
uzay-eth/friend-tree-exponent:
56f2d807ba63d19e9cb0e56d7678ae50843d3f6a
long-mathematics/friend-tree-growth:
5bd25a7d506cb64a8444b86334ab531d295f6c78

No upstream repository was modified by this investigation.
