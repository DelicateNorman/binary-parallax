# Annual parallax with two competing binary fits

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Paper](proof.pdf) · [Proof text](proof.md) · [Research record](log.md) · [Output](output.txt)

A restriction on orbital periods limits how closely two binary tracks can agree when their parallaxes differ. With ideal continuous observations we reduce the long-survey limit exactly to a projection onto two frequencies. The open question is whether coalescing or symmetric offsets always suffice. The paper proves these alternatives in three regimes.

## Reproducibility

Tested on Python 3.12.3.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0
sh run.sh
~~~

- [series.py](series.py) checks the three-frequency Gram determinant and endpoint series using exact uniform moments.
- [plateau.py](plateau.py) proves the compact inequalities in Section 6 by outward-rounded Arb arithmetic. It checks the curvature signs, derivative bracket and peak value, and handles the two sign sectors separately. It also rejects the false bound 0.08 in each sector.
- [compare.py](compare.py) tests a proposed **strict counterexample**. It independently bounds both one-variable maxima on the entire half-line. See below.
- [independent.py](independent.py) integrates the weights and projections numerically at 85 decimal digits and solves a real cosine least-squares problem separately. These are diagnostic checks.

To rebuild the PDF with Pandoc, TeX Live including newtx, latexmk and Poppler, run `sh rebuild.sh`.

## Testing a counterexample

Pass d and two signed offsets x and y as exact fractions or finite decimals. For instance this nonviolating case returns a nonzero status.

~~~sh
python3 compare.py 4 4 -5
~~~

The inputs must have positive d and distinct absolute offsets at least d. The program computes the projection by orthogonalizing the second exponential against the first. It then attempts to bound G and H strictly below that value on the entire allowed interval. Beyond a cutoff b at least 1, G and H are at most 13/b² and 4/b² respectively by the sine and cosine bounds. Compact parts use a dyadic subdivision with Arb enclosures. A positive certificate settles the question negatively. A failure, including insufficient precision or subdivision budget, is inconclusive. A strict violation could be perturbed to rational data by continuity, although a very small gap may need higher precision and larger limits.
