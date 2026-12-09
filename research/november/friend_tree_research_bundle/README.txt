Exact characterizations of the random friend-tree exponent
Research bundle prepared for Christopher D. Long, November 22, 2026

CONTENTS

friend_tree_exact_characterizations.tex
  Full proof note. Uses Can Uzay's mean-exponent existence and planting
  arguments, at commit ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa, as inputs.
  Derives a positive genealogical transfer kernel whose seeded generation
  growth factor has the exponent as its unique crossing of one; computable
  coefficients with explicit tails; convergent scalar root approximants;
  and a complete constructive hierarchy of rational lower certificates.

killed_kernel.py
  Exact rational finite killed-seed generating polynomials, explicit
  planting constants, rational Yule tails, and exact lower-bound tests.
  Its root has an extra boundary edge and can be killed. This is a comparison
  process, not the original initial-tree process.

genealogy_kernel.py
  Exact rational generation-birth coefficients for the ORIGINAL tree.
  Reuses only canonical-tree utilities from killed_kernel.py, while defining
  its own original attachment rates. Starts at the three-vertex path rooted
  at its centre. Includes an exact rational coefficient-tail bound.

RUN

Keep both Python files in the same directory. Python 3.10 or later suffices.
The exact calculations use only the standard library.

  python killed_kernel.py
  python genealogy_kernel.py

SciPy is optional. If present, the first script also compares the finite
polynomial identity with a separately assembled finite-generator matrix
exponential. Disable that floating comparison with --no-scipy.

Useful examples:

  python killed_kernel.py --seed '[[], []]' --max-vertices 7
  python genealogy_kernel.py --max-vertices 10 --s 113/200

The nested seed list represents an unordered rooted tree. [] is a vertex,
[[]] is an endpoint-rooted edge, and [[], []] is a centre-rooted three-vertex
path. The distinguished root is preserved when states are canonicalized.

The LaTeX source uses standard article, amsmath, amsthm, lmodern, geometry,
microtype, enumitem, booktabs and hyperref packages. Compile twice for its
table of contents and internal cross-references.

VERIFIED FINITE IDENTITIES

Genealogy:
  p[1,4] = 1/3; p[1,5] = 5/24; p[2,5] = 1/24.
  All exact mean core counts for n=3,...,10 agree with the pinned repository's
  verify/motif-bracket/exact_rationals_n21.txt. Probability mass and direct
  generation counts agree with accumulated promotion increments.

Killed edge seed:
  alpha_0=0, alpha_1=3/2, alpha_2=61/12, alpha_3=787/36.
  For M=2, m=1, R=8:
    f_R(2 log 2) = 1230867145173/4697620480000.
  A 199-state matrix exponential agrees within 2e-16 in floating arithmetic.

SCOPE

The root equation is infinite dimensional and retains the ambient tree.
Its growth factor is seeded, not an asserted operator-norm spectral radius.
Fixed-population compressions of that operator are nilpotent. Accurate
computation of a fixed coefficient is not an error bound for the exponent.
The rational lower hierarchy converges, but no effective outer error rate
or complete upper hierarchy is proved here. The scripts do not run the
enormous outer search. The small examples do not improve the known bracket
113/200 <= mu <= 1133/2000 and do not classify mu as rational or irrational.

ATTRIBUTION

Original model: P. L. Krapivsky and S. Redner, Emergent Network Modularity,
https://arxiv.org/abs/1706.01514 .

Existence, planting input, certified bracket, and reference mean counts:
Can Uzay, https://github.com/uzay-eth/friend-tree-exponent .
Pinned commit: ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa.
The source repository licenses prose CC BY 4.0 and code MIT. The note
attributes its adaptation of the planting argument and states the additions.
The two companion programs were written in this discussion.
