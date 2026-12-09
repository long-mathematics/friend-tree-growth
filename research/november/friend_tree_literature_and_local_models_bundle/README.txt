FRIEND-TREE LITERATURE AUDIT AND LOCAL-MODEL IRRATIONALITY
Research date: November 23, 2026
Prepared for Christopher D. Long

MAIN RESULT AND SCOPE
For every finite algebraic omega >= 0, the exponent alpha_omega of the
modified VAN leaf-redirection model is irrational. The note proves the
exact CMJ representation, unique effective Euler-Lotka root, positive
almost-sure amplitude for every finite seed, and the arithmetic theorem.
PAN is omega=0; DAN is omega=1. This is not a proof of irrationality or
transcendence of the original interacting friend-tree exponent mu.

The actual-kernel section adds a bounded holomorphic waiting kernel and a
skeleton-dependent sufficient condition to remove the critical escape
term. It explicitly uses the preceding research notes' analytic inputs;
it does not reprove those inputs or claim that the critical increment
condition has now been established. Our earlier working characterization
r_infinity(mu)=1 and certificate-based computability are not replaced by
the different VAN scalar equation.

The Mellin section proves nonvanishing and effective partial fractions,
then states the missing quantitative denominator bounds. Finite diagnostic
values are not asymptotic estimates. No inference from a local period to
the arithmetic nature of the original mu is made without a critical
transfer relation.

READING
proofs/ contains the complete 22-page PDF. source/ contains its LaTeX.
reports/ contains exact computational records and the precise Uzay audit
scope. audits/ contains mathematical and visual checks. research/ contains
longer exploratory literature notes; the polished PDF is authoritative
where a later refinement supersedes an earlier exploratory formulation.

REPRODUCING THE EXACT CHECKS
Python 3.10+ is sufficient for the root checker (standard library only):
  python code/check_van_root.py --output recomputed_van_roots.json

The Gram checker also requires SymPy:
  python code/check_mellin_gram_denominators.py --output recomputed_gram_default.json
  python code/check_mellin_gram_denominators.py --full --output recomputed_gram_full.json

The default Gram run contains 15 cases and the full run 27 cases. The
included Gram report is the executed full run. Floating-point logarithms
are clearly marked display values; determinant coefficients, clearers,
factorizations, interpolation checks and root enclosures are exact.
The irrationality theorem is an analytical proof using Siegel-Shidlovskii,
not a conclusion from a numerical root search.

BUILDING THE PDF
With a standard TeX Live or equivalent installation, change into source/
and run twice:
  pdflatex -interaction=nonstopmode -halt-on-error friend_tree_literature_and_local_models.tex

SOURCE AND AUDIT QUALIFICATIONS
Uzay's audited snapshot is
88f2f9c8c3ebc1b4e0c980db6afd97d29f3df176.
The earlier motif upper-certificate run is preserved as a prior executed
record. All seven suites at the new snapshot were not freshly rerun.
The published small boundary-counterexample checker was rerun, not
independently reimplemented. Our independent exterior no-return lower
comparison with an inert stub is not the unweighted ordering it refutes.

Our generalized Beukers family is explicitly credited as a specialization
of Dougherty-Bliss-Koutschan-Zeilberger. No novelty or priority claim is
made for that family, the classical arithmetic theorem, or this newly
written model application without further literature review.

Brown source provenance: the official arXiv HTML displayed August24,2026;
a separately inspected PDF displayed April23,2026. The bibliography
specifies that its August date is the HTML date. A bare determinant decay
criterion lacks degree-sensitive normalization; Appendix A explains the
specific issue in printed Lemma7.8 and the corrected criterion actually
used here. Litsey's reported formal code was not independently audited.

All external primary sources are linked in the PDF. This bundle includes
no downloaded external papers or external Git repository checkout.

INTEGRITY
MANIFEST.json records SHA-256 hashes and byte counts for all other files.
Check the manifest before comparing independently regenerated reports.
Time stamps and Python/SymPy versions in regenerated reports can differ.
