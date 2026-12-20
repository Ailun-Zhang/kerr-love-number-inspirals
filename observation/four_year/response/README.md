# Four-year phase and response tables

These arrays underlie the smooth-return upper bound, the mass and age controls and the single-grid comparison. For the calibrated short-return bound use [short_return](../short_return). For the 0.95-gain long-return bound, the matched static-amplitude example and the last-day cuts at zero sweep use [comparison](../comparison).

Run from this directory. The first command checks the numerical ledgers and analytic tails. The remaining commands replay the partitions, orbit budgets, direct radiation, smooth density and likelihood calculations.

~~~text
python -B check.py
python -B cover.py
python -B orbit.py
python -B direct.py
python -B witness.py
python -B smooth.py
python -B scores.py --full
~~~

The complete score reconstruction is the slowest step. Use **python -B scores.py --full --case free** for the fixed-grid branch alone. See [the method](METHOD.md), [fixed-grid thresholds](data/risk_free.csv) and [mass thresholds](data/risk_mass.csv).

The fixed-grid FREE value of .9962768 assumes matched carrier calibration. The smooth dual upper bounds .12730 and .13825 refer to unit gain, with and without the foreground. The retimed AGE control with a half-width of .25 M achieves a lower bound above .9994 at zero extra error or above .966 with an extra .5 whitened units on both hypotheses.
