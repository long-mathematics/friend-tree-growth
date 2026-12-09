UNIFORM LOWER GROWTH AND MELLIN ARITHMETIC
Random friend tree research, November 22, 2026
Prepared for Christopher D. Long

MAIN FILES

friend_tree_uniform_growth.pdf  Complete mathematical note.
friend_tree_uniform_growth.tex  Standalone LaTeX source and bibliography.
inert_growth_kernel.py         Certified rational scalar generation coefficients.
mellin_polygamma.py            Constructive symbolic one-burst Mellin decomposition.
verify_growth_arithmetic.py    Exact denominator, height, and separation checks.
uniform_growth_verification.json  Recorded verification results and example.

The bundle includes core_clock_kernel.py, required by the inert calculator
and arithmetic checker, and the earlier companion notes and implementations.

NEW PROVED RESULTS

For every newborn environment x and every genealogical depth m,

    A_m(s;x) >= A_m^infinity(s) / [12(s+3)].

The rational constant does not depend on m or the exterior environment.
The proof uses a preparation race and an exterior birth-death process
whose permanent no-return probability is at least 1/6. It compares the
entire future descendant dynamics using independent exterior randomness.

Consequently the inert-parent growth factor is an actual limit, with

    r_infinity(s) = lim_m A_m^infinity(s)^(1/m)
                  = sup_m [A_m^infinity(s)/(12(s+3))]^(1/m).

Using the existing high-degree planting comparison, its unique crossing
of 1 is the original exponent mu. This proves the complete scalar lower
criterion: s < mu if and only if some A_m^infinity(s) > 12(s+3).
The uniform lower matrix tests are complete as well.

The note also proves an exact rational core-ring tail for computing each
coefficient, a constructive polygamma decomposition for one-burst joint
harmonic moments, and finite-history denominator/height/separation bounds.
The present common clearing factor grows too fast for a fixed geometric
spectral error by itself to imply irrationality; this limitation is proved.

RUN THE RATIONAL CALCULATOR

Python 3.10 or later, standard library only. Keep core_clock_kernel.py in
the same directory.

    python3 inert_growth_kernel.py --check
    python3 inert_growth_kernel.py --s 1 --generation 1 --core-rings 6 --max-births 8
    python3 verify_growth_arithmetic.py

The coefficient calculator reports exact rational lower/upper endpoints,
separate ring and birth-budget errors, and whether the lower value exceeds
12(s+3). A null choice of the inert parent consumes a core ring but no real
birth. The lower and upper endpoints enclose a discounted coefficient,
not the exponent itself. Decimal displays are approximate.

Optional complete lower search:

    python3 inert_growth_kernel.py --s 1/2 --search --max-stage 3

This is an illustrative finite search, not a practical exponent solver.
Without --max-stage, the search has no finite budget and no termination
guarantee when s >= mu. No search-length bound near mu is proved.
NO_CERTIFICATE_WITHIN_FINITE_BUDGET makes no assertion about s-mu.

RUN THE SYMBOLIC MELLIN DECOMPOSITION

Requires SymPy; the independent numerical audit also uses mpmath.
Install them in your chosen Python environment if needed:

    python3 -m pip install sympy mpmath
    python3 mellin_polygamma.py --sites '1,1;1,1'
    python3 mellin_polygamma.py --check

Each pair is (initial leaf count ell, core degree c), with ell >= 1 and
c >= 0. The result is the exact rational part and the polynomial
coefficients of polygamma(j,a+1), j=1,...,number_of_sites.
The algorithm checks cancellation of the regularization residue and
digamma coefficient. Its classification is for the stated one-burst
harmonic moments, not arbitrary multi-ring compositions or the full kernel.

VERIFICATION AND SCOPE

The infinite coupling, planting, Fekete, and critical-root arguments are
proved in the note and were separately audited. The code checks finite
identities and truncation formulas; no formal proof-assistant verification
is claimed. All rational checks use exact integers and Fraction arithmetic.
The symbolic polygamma identities use exact SymPy algebra; the independent
hypergeometric integrations are high-precision numerical checks.

No improved numerical bracket for mu is computed. The equality between
the uniform upper growth radius and the inert lower growth radius remains
open. No fixed-matrix Perron convergence, spectral-gap expansion, effective
outer convergence rate, or irrationality/transcendence theorem for mu is
claimed. The specific arithmetic classifications concern kernel moments.

The exponent existence, bracket, and high-degree planting inputs are from:
https://github.com/uzay-eth/friend-tree-exponent/tree/ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa

The special-value irrationality input is Calegari-Dimitrov-Tang:
https://arxiv.org/abs/2408.15403

COMPILE THE NOTE

On a standard LaTeX installation with the packages in its preamble:

    pdflatex friend_tree_uniform_growth.tex
    pdflatex friend_tree_uniform_growth.tex

All proof fragments and bibliography entries are included in the source.
