CERTIFIED NUMERICAL PROGRESS FOR THE FRIEND-TREE EXPONENT
25 November 2026

Read friend_tree_certified_numerics.pdf for the complete mathematical note.
This archive contains its LaTeX sources, standard-library Python checkers,
the published Gold2 receipt used as input, and exact output receipts.

RESULT FOR THE ORIGINAL EXPONENT

214826690138359329/379744571862500000 <= mu
  <= 895954594322810301/1583694840350000000.

Outward decimal bounds:
0.56571365611552429698 <= mu <= 0.56573689040042738876.

These accurately printed endpoints do NOT specify twenty digits of mu.
They certify four rounded decimal places: 0.5657. The interval is
1.13215438165 percent narrower than the published Gold2 enclosure.

The new Gold2 calculation inherits the upstream verified local-row results.
It proves and checks sharper aggregation and comparability. It does not
rebuild the large potential tables or replay the original local verifier.

OTHER NUMBERS ARE COMPONENTS, NOT MU

At the rational discount s=0.56564, the complete killed one-core response
is 0.23874151221939855536815883776263325962..., with interval width 9e-70.
The first-promotion lower comparison is
0.27488875071132603566267068131905481946..., with width 1.2e-69.
The latter includes later root direct births and an additional first-child
virgin-copy contribution. Its upper endpoint bounds only that comparison,
not the full physical response. The full trigger equals 1 at mu.

REPRODUCTION (Python 3, standard library only; run without -O)

python3 gold2_joint_reaggregate.py --output gold2_joint_reaggregation_receipt.json
python3 star_boundary_probe.py
python3 one_core_solver.py
python3 one_core_solver.py --first-promotion --output first_promotion_solver_receipt.json

The three main calculations run in seconds on this workspace. Timings in
receipts are descriptive and are not part of the mathematical certificate.
Assertions verify exact rational inequalities and directed integer bounds.
The tree enumeration checks 987 unlabelled core-tree shapes through 12
vertices and both certificate sides; the proof applies to every finite tree.

Build the PDF with pdflatex (two passes) from friend_tree_certified_numerics.tex.
The source uses standard AMS, geometry, lmodern, microtype, hyperref and
fancyhdr packages.

UPSTREAM SOURCES AND PROVENANCE

Uzay repository revision: 56f2d807ba63d19e9cb0e56d7678ae50843d3f6a
Long repository revision: 5bd25a7d506cb64a8444b86334ab531d295f6c78

Gold2 receipt:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/neon2/quintet-cert/certificate_gold2.json
Gold2 proof:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/neon2/quintet-cert/PROOF.md
Gold2 exact verifier:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/neon2/quintet-cert/verify_quintet.cpp
Gold2 preset support cutoffs:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/neon2/quintet-cert/build_quintet.cpp
Coefficient bounds and header validation:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/neon2/quintet-cert/quintet_format.hpp
Physical scalar trigger:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/astra/source/round2/finite/gauge/physical-trigger.md
Earlier one-core excursion resummation in an auxiliary construction:
https://github.com/uzay-eth/friend-tree-exponent/blob/56f2d807ba63d19e9cb0e56d7678ae50843d3f6a/round2/proofs/astra/source/round2/finite/gauge/recursive-excursions.md
Effective computability of the original exponent:
https://github.com/long-mathematics/friend-tree-growth/blob/5bd25a7d506cb64a8444b86334ab531d295f6c78/sections/original/computability.tex

The six global motif caps are factual data in gold2_original_receipt.json.
Their weighted aggregation constants are proved optimal using only these
global caps and supports; this does not prove optimality of the original
state-specific potential residuals.

The exact Schur identity in the note isolates the remaining multicore
continuation vector. No two-sided high-precision certificate for that
vector, no 20-digit value of mu, and no irrationality or transcendence result
is claimed.
