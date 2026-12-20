# Cross-grid Kerr injection

The fixed-orbit, eight-harmonic test is calibrated on one discrete Kerr trajectory. This check injects the opposite trajectory at the same physical times. It tests sensitivity to the carrier calibration. Neither trajectory is designated as nature. The calculation does not set an upper bound on optimal inference in a different experiment.

## Run

Use Python 3.12 with NumPy and SciPy. Leave assertions enabled.

~~~sh
python -B cross_filters.py
~~~

The script reads the four included NPZ files. At gain 1.05 the rounded, conservative probability ceilings should be 0.444708 and 0.470254. At gain 1 they are 0.929423 and 0.954787. The same sums can be checked independently in Wolfram Language by evaluating cross_probability.wl. That file starts with the rounded displacements in the probability input.

To trace all 20 active witness rows and the carrier maps back to the adjacent observation inputs, also install the version of Numba in [the environment file](../../requirements.txt) and pass its root directory.

~~~sh
python -B verify_sources.py ../response
~~~

The extra check reads compact.py, scores.py, data/modes_*, data/age_*, data/lag_* and data/free_* from that directory. It reconstructs the chosen directions, compares their supports to scores.py and checks the common-time phase and power maps. It does not replay the full bank. Tested with NumPy 2.4.6, SciPy 1.17.1 and Numba 0.65.1.

## Inspect the input arrays

The suffix names the reference template. For reference the injection is dense, and conversely. The 501 rows share the same 20 masked epochs. Each of eight columns is one line J=(n,k,m).

~~~python
import numpy as np
M = np.load("intergrid_reference.npz", allow_pickle=False)
W = np.load("cross_filters_reference.npz", allow_pickle=False)
delta = (M["phase_alt_at_ref"] - M["phase_ref"]) @ M["J"].T
assert np.array_equal(delta, M["delta"])
idx = W["idx"]
X = (np.sqrt(M["w_alt_at_ref"]) * np.exp(1j*delta)).ravel()[idx]
omega = M["columns"][:,:,0].ravel()[idx]
t = -0.5859375
response = (W["F"] * (X*np.exp(-1j*t*omega))[None,:,:]).sum(axis=2)
print(np.linalg.norm(response,axis=1).max())  # about 8.15542
~~~

The three fundamental angles are unscaled radians. T_ref and T_alt use q times observer time divided by M. Hermite interpolation applies hermite_coeff to the four columns consisting of phase_alt and omega_alt/q at hermite_left and its next index. The alternate Stokes vector is evaluated on its retimed orbit, with reference antenna, exposure, noise and masks held fixed. w_ref and w_alt are the original joint line powers. w_alt_at_ref contains the retimed injection.

The flattened index idx selects 8 by 481 active quadratures, ordered by descending reference weight within each harmonic. F stores conjugated unit contrasts. Spare directions have zero displacement in this check. The full statistic still has 16 real Gaussian noise dimensions. rows are zero-based indices into the FREE bank.

A report requires some clock where all scores pass. At every one of the 1,025 clocks the strongest saved witness gives a lower bound on the largest displacement. Round 33 central bounds down to thousandths and the other 992 down to 14.3. Summing the resulting noncentral chi-square CDFs gives the ceilings above. This bound requires no independence between clocks or between filters.
