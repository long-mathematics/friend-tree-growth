FRIEND-TREE EXPONENT: EXACTNESS AND COMPUTABILITY PROGRESS
Prepared November 22, 2026.

This bundle contains the complete LaTeX source of the new progress note,
a standard-library exact arithmetic checker, and its verification result.
The companion PDF was rendered and visually reviewed separately.

STATUS
The exact pressure characterization of mu, its finite coefficient calculator,
and the complete strict-lower test are prior results restated with proofs
and explicit prior inputs. New results include uniform variance and sharp
second-moment growth, parent stabilization, rational comparison hitting-time
transforms, and boundary perturbation/resolvent criteria.

The uniform bounded-resolvent-increment hypothesis is NOT proved.
The note therefore does NOT establish a terminating arbitrary-precision
computation of mu, equality of pointed and uniform growth, or irrationality
or transcendence. Conditional statements are labeled in the mathematical text.

FILES
friend_tree_exactness_and_computability.tex -- single-file LaTeX source
verify_boundary_progress.py -- exact finite algebra checks, standard library
boundary_progress_verification.json -- recorded output (790 checks passed)

VERIFY
python3 verify_boundary_progress.py

The checker verifies finite algebra, including independent rational linear
systems for comparison hitting times. It does not replace the coupling proofs
or prove the open uniform increment bound.

BUILD
Compile the LaTeX source twice with a standard pdflatex installation.
It uses amsmath, amssymb, amsthm, mathtools, lmodern, geometry, microtype,
booktabs, xcolor, and hyperref. There are no external figures or input files.

PRIOR INPUTS
https://arxiv.org/abs/1706.01514
https://github.com/uzay-eth/friend-tree-exponent
Pinned repository revision: ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa
Preceding note: Uniform lower growth and Mellin arithmetic for the random
friend tree (November 22, 2026), already supplied in the research conversation.
