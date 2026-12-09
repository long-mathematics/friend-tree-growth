# Friend-tree growth: controlled moments, boundary returns, and arithmetic witnesses

Research continuation prepared for Christopher D. Long, November 23, 2026.

## Main document

`friend_tree_boundary_arithmetic_progress.pdf` contains the complete new proof note.
The identically named `.tex` file is self-contained and includes all four new
sections. With a standard TeX Live installation, run `pdflatex` twice to compile
it. The component section sources are also included for further research.

The mathematical claims distinguish the finite-seed mean exponent `mu` from
the uniform newborn-environment exponent `lambda`. The existing interval
remains unchanged:

    0.5650 <= mu <= lambda <= 0.5664485422.

This continuation does NOT prove equality of the two exponents, effective
two-sided computability of mu, irrationality, or transcendence.

## New results and the remaining targets

1. Every fixed moment, under arbitrary predictable root arrivals of intensity
   at most 1/2, has normalized uniform growth exponent lambda.
2. Persistent input of intensity at least rho gives effective inverse-degree
   exponential moments precisely in the uniform range p < 2*rho. Frozen-parent
   growth has a strict interpolation bound if mu < lambda.
3. Under a hypothetical gap, newborn histories with a bounded parent, and the
   hybrid process which deletes incoming arrivals after a sufficiently high
   parent-degree crossing, have growth exponents strictly below lambda.
4. Restoring the deleted channel gives an exact renewal upper bound. A gap
   would force the critical hybrid transform to be at least lambda*(M+1).
   An upper estimate contradicting that linear growth would close the gap;
   no such estimate is proved here.
5. The exact signed one-leaf gradient generator, its paired waiting-event
   kernel, and a uniform degree-sensitive finite-time bound are derived.
   The present finite-time bound grows too fast to settle the critical case.
6. A sharper permanent comparison gives survival probability at least 43/216
   and improves the complete lower-certificate constant. It also proves that
   the old fixed-normalization pressure residual is at least 7/43 at mu.
   Thus this specific witness family cannot yield tiny arithmetic residuals.
7. Strict algebraic lower roots, derivative bounds, and conditional finite
   degree/height exclusion tests are explicit. The final arithmetic task
   requires a different normalization or an exact critical relation with
   proved nonvanishing and height control. No arithmetic class is established.

## Reproduce the new exact checks

Python 3, standard library only; run from this directory:

```sh
python3 check_defect_progress.py --output reports/defect_progress_checks.json
python3 check_arithmetic_progress.py --output reports/arithmetic_progress_checks.json
```

The first script uses the included `core_clock_kernel.py` and checks 1,086
gradient intertwinings, 204 initial slopes, 424 paired-burst marginal identities,
48 prefix-mass identities, and 120 coupling-probability rows, all in exact
rational arithmetic. The second verifies the killed-chain calculations,
survival constants, and derivative/degree inequalities. Both supplied reports
record PASS. These finite checks validate implementation bookkeeping; the
all-state conclusions are proved in the note. They are not a formal
proof-assistant verification. No simulation or numerical fitting is used for
the new theorem statements.

## Supporting material and provenance

`prior_notes/` contains the four preceding notes cited as inputs in the new
document. `supporting_sources/` contains the permanent-comparison and
waiting-event Mellin derivations. Read earlier notes together with the current
definitions and explicit distinction between mu and lambda; the new note is
the current statement of what this continuation establishes.

Original model: P. L. Krapivsky and S. Redner, *Emergent Network Modularity*,
https://arxiv.org/abs/1706.01514.

Original exact-arithmetic exponent certificate: Can Uzay,
https://github.com/uzay-eth/friend-tree-exponent,
pinned revision `ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa`.
The large upstream certificate and its binary data are not duplicated here.

`MANIFEST.sha256` records each file's SHA-256 digest, excluding the manifest
itself. The ZIP has also been checked for entry integrity after creation.
