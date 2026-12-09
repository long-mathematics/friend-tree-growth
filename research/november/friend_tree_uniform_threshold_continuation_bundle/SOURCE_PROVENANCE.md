# Source and verification provenance

- Upstream repository: https://github.com/uzay-eth/friend-tree-exponent
- Upstream revision: `ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa`.
- Unchanged certificate SHA256: `3a4aef888a5b567a8ada05f9546f98c979d361da9f9b33ba6e794eb91fb30abe`.
- Current exact continuation checker SHA256: `058db926b860db17fd90aab6a8be3817956f9c14061f5e4a0132b095b90f72f2`.
- Earlier reporting revision used by the repeat run: `9b9d58c22f64842ced1ea609e3a0c22ad31c5bac285abd1f47c5302d6c2fa04b`.

The new checker reads the unchanged binary, reconstructs signed grouped upper
weights, and re-evaluates all 484,138 original vertex equations with exact
Python rational arithmetic. The corrected inequalities are
`delta - (nu-beta)*Q + tau*(beta-b) >= zeta`, including all original tail
corners with their matching pre-promotion weight and promotion fraction.

The original edge, vertical, and cherry inequalities are inherited from the
prior complete exact GMP verification of this same binary. The continuation
neither modifies those certificate tables nor claims to rerun all 17,329,108
original inequalities. The original source pinning and all-check regeneration
script are included so that the inherited checks can also be reproduced.

The observational diff adds a minimum-reserve recorder to already-evaluated
original vertex rows. It changes no original certificate inequality or table.

The repeat report was produced in a separate execution of the same
implementation, with an earlier version of the output metadata. Agreement is
a repeat-execution check, not verification by a separate implementation.
The fixed-parameter continuation command bypasses numerical discovery and
uses exact arithmetic for every decisive inequality.

The actual-resolvent calculator uses the same exact core-ring kernel and the
corrected seed. Its small-depth checks validate recurrence and mass bookkeeping
against that original kernel. Its rigorous infinite-series error bound is a
mathematical consequence of the accompanying supersolution theorem, not a
conclusion inferred from those finite tests.
