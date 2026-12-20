# Stationary inversion

For a real dimensionless spin $\chi$ with $0<|\chi|<1$, the linear responses are expressed as complex multiples of their Kerr values. The [map](response_map.py) reads the projected stationary coefficients in [radial](radial/). A key such as 31 denotes multipole degree three and azimuth one. The 21 entry is a current response. In the polynomial variable $u=i\chi$, reality across opposite azimuths replaces $u$ by $-u$.

Run from this directory with the dependencies in the [root requirements](../requirements.txt).

~~~sh
python -B invert.py
~~~

The program reads [five independent projections](tests/) for the two multipole sets denoted O and R. It reconstructs the response ratios using exact rational arithmetic, then predicts the separate H and J results. It checks the quadrupole torque identity and writes a numerical conditioning table to **../build/stationary/conditioning.csv**. The conditioning plot uses [the same stationary map](../plots/conditioning.py).

The input polynomials come from the projected radial equations. This replay tests the inversion and predictions given those polynomials. It does not regenerate the complete nonlinear metric. Changing the linear basis or admitting lower-degree mixing requires changing the input data and the inverse map together.

The optional Wolfram Language calculation is [exchange_map.wl](exchange_map.wl). Evaluate the file with Get using its full path so it can locate the radial coefficient tables.
