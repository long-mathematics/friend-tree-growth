EXACT WAITING-EVENT ELIMINATION AND CONTROLLED CORE REDUCTION
Random friend tree research note, November 22, 2026
Prepared for Christopher D. Long

CONTENTS

friend_tree_core_reduction.pdf   Complete 17-page mathematical note.
friend_tree_core_reduction.tex   Standalone LaTeX source, with bibliography.
core_clock_kernel.py            Standard-library Python exact-arithmetic implementation.
core_reduction_verification.json  Recorded finite checks and a reproducible example.

The bundle also includes the earlier exact-characterization and EIT notes and
their source files, plus the earlier killed-kernel and genealogy implementations.
The new note uses the earlier pointed growth characterization as an input.

WHAT IS PROVED IN THE NEW NOTE

1. Independent leaf-clock events are integrated exactly using a joint Yule
   resolvent. Its entries are beta functions and its conditional allocation
   is Dirichlet-multinomial (Polya).
2. The next-core-promotion kernel is a convergent geometric operator series.
   Finite positive approximations have explicit rational missing-mass bounds.
3. A graphical coupling controls the influence of distant initial environment
   and of components entered through vertices of high full degree.
4. Pruning at both cutoffs gives finitely many initial environment profiles.
   The resulting finite tagged-child matrices approximate the mth genealogical
   reward with error at most m*delta_m. Growing cutoffs make the relative error
   at most 3*m*2^(-m) and preserve the pointed upper growth factor.
5. Matrix entries admit finite positive rational approximations with certified
   row errors. All sufficient finite exponent-certificate comparisons can
   therefore be made in rational arithmetic.
6. Degree histograms do not give exact closure. Exact waiting-time elimination
   generates trigamma functions and joint Mellin moments of increasing order.

RUNNING THE IMPLEMENTATION

Python 3.10 or later; no third-party packages are required.

    python3 core_clock_kernel.py --check
    python3 core_clock_kernel.py --s 1/2 --core-rings 5 --max-added 10
    python3 core_clock_kernel.py --s 1/2 --core-rings 1 --relative-base 2

The second command computes a discounted first-promotion kernel from an edge
core with one leaf at each endpoint. The sum of its retained coefficients is
a rigorous lower bound on E[exp(-s*tau)], and adding the reported missing-mass
bound gives a rigorous upper bound. This interval is not an exponent interval.
Fractions in the output are authoritative; decimal displays are approximate.

Useful Python functions:
    CoreState
    burst_weight, burst_tail, one_core_ring
    first_promotion, relative_error_bound
    project_environment, materialize_profile
    tagged_profile_row

An inert boundary stub counts in a core vertex's degree. A core-clock choice
of that stub does nothing to the retained process, and the stub sends no
incoming events. It does not kill the retained process.

The tagged-profile implementation computes selected rows with a population
cutoff. It retains all dynamics within a row and projects the environment
when recording a newly born tagged child. It does not continuously prune
the evolution, enumerate the full profile set, or compute Perron eigenvalues.

VERIFICATION AND SCOPE

The recorded checks compare 210 burst entries with an independent ordered
leaf-event recursion, verify exact tails and mass conservation, check a
histogram counterexample directly in the full-tree generator, and verify
profile idempotence and short tagged-row coefficients including inert stubs.
The infinite coupling and approximation theorems are proved in the note;
finite code checks are not formal verification of those proofs.

No improved numerical interval for the original exponent, convergence of
fixed-matrix Perron roots, completeness of the uniform certificate tests,
effective error for the outer genealogical limsup, or irrationality or
transcendence result for the exponent is established here.

The original exponent-existence and bracket results are imported from:
https://github.com/uzay-eth/friend-tree-exponent/tree/ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa

The original model is:
P. L. Krapivsky and S. Redner, Emergent Network Modularity (2017),
https://arxiv.org/abs/1706.01514

COMPILING THE NOTE

On a standard LaTeX installation with the packages named in the preamble:
    pdflatex friend_tree_core_reduction.tex
    pdflatex friend_tree_core_reduction.tex

No external TeX fragments or bibliography files are required.
