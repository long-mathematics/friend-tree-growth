SIGNED CONSTRUCTIONS FOR THE FRIEND-TREE EXPONENT
Research continuation, 25 November 2026

Main report: friend_tree_signed_constructions.pdf
Main LaTeX source: friend_tree_signed_constructions.tex

STATUS

This work concerns the original exponent mu. It does not prove its
irrationality or transcendence.

The new paired continued-fraction construction has an exact connection
to T(mu)=1 and unconditional nonvanishing after primitive integer
normalization. Its required small-value estimate remains open. An
additional denominator/Bézout bound constrains its possible rate.

The note also proves a quadratic reduced-denominator obstruction for
fixed polynomial factorial filters, with a complete failure result for
one explicitly signed positive family; an exact population-cutoff phase
diagram and primitive linear-form obstruction; and local Hankel
cancellation results. The appendix gives a one-prime countermodel to
an unproved stronger Padé height inference.

ARCHIVE LAYOUT

research_signed/ contains this report, its complete sources, exact
checkers, and their data. research_irrationality/ contains the earlier
arithmetic report and source dependencies for the factorial expansion,
prime band, and physical-generator input data. Keep both directories
together; pade_probe.py reads the earlier prime_checkdata.json by a
relative path. No network connection is needed to run the checks.

REPRODUCING THE NEW CHECKS

Python 3 is required. signed_filter_checks.py uses SymPy. The other
new checkers use the Python standard library. From the archive root:

  python3 research_signed/signed_filter_checks.py
  python3 research_signed/pade_probe.py
  python3 research_signed/paired_height_checks.py
  python3 research_signed/moment_cutoff_checks.py
  python3 research_signed/prime_band_countermodel_checks.py

Run pade_probe.py before paired_height_checks.py because the latter
reads the generated Padé data. The scripts save their exact reports
beside the sources. The original-tree checker reconstructs the law
through population 11 and performs 3,141 exact checks.

The supplied fresh physical derivatives through order 12 agree with
the preceding published exact prefix. For an independent, inexpensive
generator replay and two ways to form the factorial coefficients:

  python3 research_irrationality/friend_tree_arithmetic_checks.py --max-order 8

Changing --max-order to 12 recomputes a much larger state set. It is
not required for reproducing the Padé and algebraic checks from the
included exact input checkpoint.

BUILDING THE REPORT

With a working LaTeX distribution including the packages listed in
the main source, change into research_signed/ and run:

  pdflatex -interaction=nonstopmode -halt-on-error friend_tree_signed_constructions.tex
  pdflatex -interaction=nonstopmode -halt-on-error friend_tree_signed_constructions.tex

The delivered PDF was compiled twice, checked for unresolved
references and overfull boxes, rendered, and visually inspected.

SCOPE OF THE CHECKS

The finite computations verify the displayed algebra and sampled
arithmetic. They do not establish an asymptotic Padé height bound,
convergence at mu, or an irrationality/transcendence conclusion.
The proofs explicitly state their imported original-model inputs.
The one-prime appendix models are rational scalar functions, not
friend-tree triggers and not simultaneous all-prime countermodels.

PINNED UPSTREAM REVISIONS

uzay-eth/friend-tree-exponent:
56f2d807ba63d19e9cb0e56d7678ae50843d3f6a

long-mathematics/friend-tree-growth:
5bd25a7d506cb64a8444b86334ab531d295f6c78

Exact file hashes and verification scope are recorded in manifest.json.
