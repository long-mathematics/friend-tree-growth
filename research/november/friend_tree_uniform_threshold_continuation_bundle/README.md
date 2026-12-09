# Friend-tree resolvents: continuation at the uniform threshold

The main document is `friend_tree_uniform_threshold_continuation.pdf`
(19 pages). Its complete compilable source is
`friend_tree_uniform_threshold_continuation.tex`; the four contributing
TeX fragments are also included for editing. The preceding two proof notes
are included as `friend_tree_resolvent_supersolution.pdf` and
`friend_tree_exactness_and_computability.pdf`.

With a standard LaTeX installation, compile the main source twice:

```sh
pdflatex friend_tree_uniform_threshold_continuation.tex
pdflatex friend_tree_uniform_threshold_continuation.tex
```

The general result is a finite-window construction of a nonnegative
resolvent supersolution with a uniform boundary-leaf increment bound for
every discount `s > lambda`, where `lambda` is the uniform newborn growth
exponent. The discounts admitting such a supersolution are exactly
`(lambda, infinity)`. The eliminated waiting-event kernel preserves the
construction. The same `lambda` is the growth bound of the inert semigroup
in the core-count weighted norm. The note also proves an effective undamped
series for the actual resolvent, a sublinear boundary estimate for that
resolvent, and a polynomial likelihood reduction for bounded-degree parent
environments. The equality `lambda = mu` remains unproved.

## Improved explicit bound

The primary new certified upper bound is

```
beta = 2832242711/5000000000 = 0.5664485422.
```

It uses the unchanged checked motif certificate plus the explicit correction
`tau*C`, where `tau = 5294970481/100000000000000`. The corrected potential
satisfies `L(Phi + tau*C) <= beta*(Phi + tau*C) - zeta*C`, and the same
inequality holds for the inert-component potential `chi + tau*C`, with

```
zeta = 199752266575452391/1200500000000000000000000000.
```

For every `s >= beta`, the explicit seed is

```
F_s(y) = (chi(y) + tau*C(y)) / [zeta + (m+tau)*(s-beta)].
```

Its ordinary-arrival increment bound is `(J+tau)/denominator`; its growth
bound is `(Abar+tau)*C/denominator`, where

```
m    = 2989767809/10000000000
J    = 338409055893/5000000000
Abar = 8424600447/5000000000.
```

The eliminated waiting-event kernel then gives another supersolution
`U_s = T_s F_s`, with boundary-leaf increment bound
`[(J+tau)/denominator] * [max(1,1/s) + 2/(s+1)]`.
The proof is in `continuation_supersolution.tex`, which also records the
intermediate improvement from retaining vertex types. This remains an upper
bound and a supersolution on the stated range; it does not identify the exact
exponent or construct the family for every `s > mu`.

## Reproduce the new exact row checks

These commands assume the original reproduction bundle's certificate has
been decompressed to `work/upper_5665.bin`. The scripts use only the Python
standard library and the included original evaluator/kernel modules.

```sh
python3 continuation_certificate_bounds.py --certificate work/upper_5665.bin --perturb-core --verify-beta 2832242711/5000000000 --verify-correction 5294970481/100000000000000 --output work/continuation_perturbed_bounds.json
```

This fixed-parameter command computes signed integer motif maxima and
rechecks all 484,138 vertex rows in exact rational arithmetic. It preserves
the original 17,329,108-inequality certificate and inherits its unchanged
edge, vertical, and cherry checks. Its report includes category counts,
active states, exact promotion fractions, feasible correction interval,
minimum reserves, and the source and certificate hashes.

The optional command without `--verify-beta` and `--verify-correction`
uses floating point to propose a rational target, followed by complete exact
verification of the proposal. Discovery is unnecessary for reproduction.

## Evaluate and check the corrected supersolution

```sh
python3 continuation_supersolution.py --certificate work/upper_5665.bin --s 56645/100000 --max-added 8 --output work/continuation_newborn_interval.json
python3 continuation_verify_evaluator.py --certificate work/upper_5665.bin --output work/continuation_evaluator_checks.json
```

`CorrectedSupersolution` is the primary Python class. The earlier
`ContinuationSupersolution` class retains the intermediate uncorrected
vertex-type construction. The corrected checks exercise 20 states at
`s=beta`, `s=beta+10^(-7)`, and `s=1133/2000`: 60 exact generator inequalities,
103 corrected leaf increments, 94 corrected promotion increments, and
14 nested kernel intervals. These finite checks support the implementation;
the all-state statement follows from the finite certificate decomposition
and the interpolation proof in the note.

## Certificate availability and standalone regeneration

This small addendum deliberately contains no certificate binary or compressed
copy. Reuse `upper_5665.bin` from the preceding full reproduction bundle and
place it at `work/upper_5665.bin`, or regenerate it using the included unchanged
upstream sources:

```sh
python3 verify_supersolution_certificate.py --repo upstream --output work
```

Regeneration requires `gcc`, OpenMP, GMP development headers/library, and
Python 3.10 or newer. It builds the original rational certificate and reruns
all of its original exact inequalities. No network access is required.
The new continuation checks themselves need only Python and the checked
binary, whose mandatory SHA256 is

```
3a4aef888a5b567a8ada05f9546f98c979d361da9f9b33ba6e794eb91fb30abe
```

The raw binary is 138,446,792 bytes. All required Python modules for the
commands in this addendum are included; no third-party Python package is used.

## Evidence, attribution, and scope

`reports/continuation_perturbed_bounds.json` is the current fixed-parameter
exact verification report. `reports/repeat_verification_same_implementation.json`
records a separate execution of the same checker before additional reporting
metadata was added. Both runs agree on `beta`, `tau`, and `zeta`. This repetition
is not a different implementation or a fully independent code audit.
The inherited full certificate log and original observational slack diff are
included separately. `SOURCE_PROVENANCE.md` gives hashes and provenance.

The unchanged upstream source/proof subset derives from Can Uzay's
[friend-tree-exponent repository](https://github.com/uzay-eth/friend-tree-exponent)
at revision `ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa`.
Code under `upstream/verify/` is MIT licensed; upstream proofs are
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as specified in
`upstream/LICENSE`. The new correction and checker are described in the
accompanying addendum proof. The original proof is included for context by
the assembling author. `MANIFEST.sha256` covers the staged source and evidence
files and the accompanying proof documents.

## Actual resolvent: positive series with an explicit tail

`continuation_resolvent_series.py` evaluates a finite rational enclosure of the
actual discounted core-count resolvent

```
V_s(y) = E_y[integral_0^infinity exp(-s*t)*C(X_t) dt]
       = sum(Q_s^j h_s(y), j>=0),      h_s(y)=C(y)/(s+C(y)).
```

For the corrected seed `F_s <= a*C`, let `c=1/a`. The certified remainder after
`n` core-ring reward terms is bounded by

```
F_s(y) * product(1 - c/(s+k+j), j=0,...,n-1),       k=C(y).
```

At each retained core ring the integer cutoff `P>=2` keeps the final burst
leaf count strictly below `ceil(P*(ell+k+s))`, where `ell` and `k` are the
current state's leaf and core counts. The implemented positive recurrence is
`L_0=0`, `L_r=h_s+Q_s^[P] L_(r-1)`. Its certified interval is

```
[L_n, L_n + F_s(y)*product(1-c/(s+k+j), j=0,...,n-1)
            + n*a*(k+n)/P^k].
```

The program also caps the upper endpoint by the already proved majorant
`F_s(y)`. Retained kernel rows and recurrence values are memoized. All values,
products, and error bounds are exact rational numbers. At small `n` these
bounds are generally far too wide to provide a useful numerical
approximation; the deliverable establishes an effective convergent
characterization with an explicit error, rather than numerical precision
at low truncation depth.

```sh
python3 continuation_resolvent_series.py --certificate work/upper_5665.bin --s 1133/2000 --n 2 --P 2 --output work/continuation_resolvent_sample.json
python3 continuation_resolvent_series.py --certificate work/upper_5665.bin --check --output work/continuation_resolvent_checks.json
```

The default state is the newborn component. An arbitrary finite component
with one inert edge at core 0 can be supplied through the `--state` JSON
argument or the `CoreState`/`ResolventSeries` Python API. The small check suite
uses depths 0, 1 and 2, cutoffs 2 and 3, three states, and three discounts.
It verifies 54 recurrence identities against closed forms using the original
kernel's promotion/nonpromotion masses, 18 exact row-mass identities,
18 omitted-mass bounds, 54 interval-consistency checks, and 9 monotonicity
checks. No large-depth computation is claimed or needed for these checks.
The accompanying mathematical theorem proves the infinite-series remainder.
