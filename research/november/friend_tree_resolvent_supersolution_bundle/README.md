# Friend-tree resolvent supersolution: reproduction bundle

This bundle gives an exact evaluator and reproducible checks for an explicit
supersolution on every finite core component with one inert parent edge.
The principal construction is

- `F_s(y) = chi(y) / d_s`, where `chi` is the finite motif potential obtained by
  replacing the exterior parent endpoint by `INF` and removing its own weight;
- `(s - L_infinity) F_s >= C`;
- `0 <= F_s <= (A/d_s) C`;
- `|F_s(y') - F_s(y)| <= J/d_s` for every ordinary vertex arrival, including
  addition of one boundary leaf.

The boundary remainder is **zero**, by retaining the auxiliary parent's exact
assigned vertex drift before taking the algebraic large-parent limit.
The waiting-event kernel gives the further supersolution `U_s = T_s F_s`.
`one_step_interval` evaluates certified rational intervals for that kernel step.

## Proven parameter range

The construction is proved for every

```
s > nu_star = 5855965132053781 / 10337140174500000
            = 0.566497603128133047839226628647280901782261112744476308349203...
```

It does **not** establish a construction for every `s > mu`, determine the exact
exponent, or prove irrationality or transcendence.
The uniform jump and parent-cancellation arguments are mathematical proofs in
the accompanying note; finite evaluator checks support the implementation and
do not replace those proofs.

The exact constants are

```
nu  = 1133/2000
eta = 24776800469/2500000000000000
m   = 2989767809/10000000000
A   = 20674280349/5000000000
J   = 338409055893/5000000000
```

For `nu_star < s <= nu`, set `d_s = eta + A*(s-nu)`; for `s >= nu`, set
`d_s = eta + m*(s-nu)`.  At `s=nu` the denominator is `eta > 0`.
The global certificate also gives the improved upper mean-growth exponent
`mu <= nu_star` and the finite-size bound

```
E[C_n] <= (14606753031/2989767809) * product(1 + nu_star/j, j=3,...,n-1).
```

## Requirements

Python 3.10 or newer is sufficient for the exact evaluator and its finite
cross-checks; all Python dependencies are included or in the standard library.
Full certificate reproduction additionally requires `gcc`, OpenMP, GMP
development headers and library, and `gzip`.
Run the following commands from this bundle's root directory.

### 1. Unpack the certificate and evaluate the constructed functions

```sh
mkdir -p work
gzip -dc certificate/upper_5665.bin.gz > work/upper_5665.bin
python3 resolvent_supersolution.py --certificate work/upper_5665.bin --s 1133/2000 --max-added 8
```

The evaluator checks the complete binary's SHA256 before using any table.
The uncompressed binary is 138,446,792 bytes, with hash

```
3a4aef888a5b567a8ada05f9546f98c979d361da9f9b33ba6e794eb91fb30abe
```

The command reports exact rational values of `F_s` at the newborn state,
its generator residual, a uniform boundary increment bound, and an interval
for `T_s F_s` with an exact omitted-mass bound.  Other finite components can be
specified through `CoreState` and the `MotifSupersolution` Python API.

### 2. Run the independent finite evaluator cross-checks

```sh
python3 verify_supersolution_evaluator.py --repo upstream --certificate work/upper_5665.bin --output work/evaluator_checks.json
```

This imports the original repository's independent `PyCert` class from
`upstream/verify/motif-bracket/verify_python_cross.py`.  That class has no
external data dependencies.  The script compares 20 finite potentials and
20 algebraic large-parent limits, checks 60 exact generator inequalities,
103 leaf increments and 94 promotion increments, and checks 14 nested
waiting-kernel intervals.  The original upstream module's separate standalone
command is not needed for this bundle.

### 3. Recheck all exact GMP inequalities and the strict reserve

```sh
python3 verify_supersolution_certificate.py --repo upstream --output work --reuse-binary
```

This verifies pinned upstream source hashes, creates the observational
minimum-slack instrumentation, compiles the exact GMP verifier, and reruns all
17,329,108 original inequalities plus 37 finite-tree checks.  It records the
minimum over all 484,138 vertex rows, including analytic-tail endpoints,
and extracts all displayed constants from the checked binary.
The instrumentation only records already-computed rational differences; it
changes no certificate inequality or table.

To regenerate the certificate from the original builder as well, omit
`--reuse-binary` and use a separate output directory:

```sh
python3 verify_supersolution_certificate.py --repo upstream --output rebuilt
```

The builder uses floating-point proposals; acceptance is by exact GMP
inequalities and the pinned binary hash.  The mathematical result uses the
checked rational certificate, not floating-point accuracy.

## Included evidence and provenance

`reports/` contains the successful exact-verification log, exact constants and
hashes, evaluator check report, an exact newborn one-step interval, the
instrumented verifier, and its observational diff against the unchanged
upstream verifier.  These are the results already obtained for this bundle.
`MANIFEST.sha256` records every bundled file, including the final note and TeX source.
The 15-page note is `friend_tree_resolvent_supersolution.pdf`. To rebuild it
with a standard TeX Live installation, run `pdflatex friend_tree_resolvent_supersolution.tex` twice.

The certificate and upstream files derive from Can Uzay's
[friend-tree-exponent repository](https://github.com/uzay-eth/friend-tree-exponent)
at revision `ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa`.
The files under `upstream/` are unchanged copies of the minimal source and
proof subset used here.  The new root-level scripts and the observational
diff implement the supersolution construction and its checks.
Upstream code is MIT licensed; upstream prose and proofs are
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as specified in
`upstream/LICENSE`.  The included upstream proof files establish the motif
certificate and the existence/identification of the exponent; this bundle's
new supersolution argument is given in the accompanying note.
