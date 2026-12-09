# Friend-tree transcendence continuation

Research continuation by Christopher D. Long, November 23, 2026.
Baseline: `long-mathematics/friend-tree-growth` at
`6ee9d6e6402699e02860eb02dde319d28a6df385`.

This note derives the exact first-promotion transform of the original
inert-newborn process, its positive rational reduction, accelerated
enclosures, rational telescopability classification, and sharp primitive
denominator growth at rational discounts. It also proves an exact
coefficient-height law at every positive algebraic discount, identifies the
precise E/G-function exceptions, and audits relevant E*-function literature.

**It does not prove irrationality or transcendence of the original exponent.**
The first-promotion transform is one component of the original kernel, not
a characteristic equation for the complete interacting tree. The original
repository manuscripts are unchanged.

## Files

- `friend_tree_transcendence_progress.tex`: complete proofs and dependencies.
- `output/pdf/friend_tree_transcendence_progress.pdf`: compiled research note.
- `scripts/check_first_promotion.py`: Python standard-library checker.
- `verification/first_promotion_checks.json`: exact reference checks and intervals.

## Reproduction

```bash
python3 scripts/check_first_promotion.py --check
mkdir -p output/pdf
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=output/pdf friend_tree_transcendence_progress.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=output/pdf friend_tree_transcendence_progress.tex
```

All finite pass/fail decisions use exact integers or fractions. Floating
denominator-growth diagnostics are explicitly exploratory and do not prove
asymptotics. The infinite tail and number-theoretic statements require the
written proofs, not just a successful checker run.

Authorship and MIT licensing follow the source research project. Prior work
and literature are cited separately in the note. AI tools assisted with
exploration, independent checking, and document preparation.
