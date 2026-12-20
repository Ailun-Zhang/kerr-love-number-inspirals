# Four-year network

This experiment uses a detector-frame primary mass of one million solar masses, secondary mass of 30 solar masses, spin 0.8 and distance 1 Gpc. The network consists of LISA, Taiji-p and TianQin with prescribed geometry and noise. Mass-unit delays refer to the primary. Of the 501 nominal epochs, 481 remain after the five resonance windows are masked.

From the parent directory use **python -B verify.py --part four-year**. For the complete score and response replay append **--full**. Each subdirectory also has a local command guide.

| Directory | Model and interpretation |
|---|---|
| [short_return](short_return) | Calibrated half-width 0.5 M with eight resolved harmonics, free phase origins, a common clock, gain 0.95–1.05 and interpolation in the measured carrier-phase discrepancy. The prescribed orbital-rate and observer-time corrections are included. |
| [response](response) | The response tables, smooth 49 M alternatives, direct wave and the two mass controls. The smooth witness uses all retained harmonics. The AGE calculation changes the mass ratio and observation age explicitly. |
| [comparison](comparison) | Recompute gain dependence, Gaussian strip bounds, threshold crossings and the matched static-amplitude example. Also checks the clipped final-day cuts at zero sweep. |
| [cross_grid](cross_grid) | Inject the other carrier into the matched-grid comparison. Its low success under mismatch is a statement about one procedure. |
| [phase_labels](phase_labels) | A separate half-width 0.25 M study with five derivatives of phase and offsets at most 0.25 ppm. These phase coordinates differ from the retimed physical mass controls and from the BBO 10 ppm phase labels. |
| [coherence](coherence) | First 106 epochs and six disjoint phase segments. The latter measures sensitivity to a loss of phase coherence without solving transient resonant dynamics. |
| [late_windows](late_windows) | Full quadratic sweep and fifteen flights for a specified pair of alternatives at each cut. With matched SNR the one-, three- and seven-day upper bounds are .062, .151 and .905. |

### Which numbers belong together?

For the calibrated four-year comparison use the short-return lower bound above .9851 and the 49 M upper bound below .125. The latter uses a gain of .95, one admissible point in the calibration family. The known-grid comparison often labeled FREE gives .9962768 under matched calibration. The unit-gain smooth dual upper bounds are .12730 with foreground and .13825 without foreground. Each row retains its own assumptions.

The local AGE mass test covers absolute offsets of 4.5 ppm in the mass-ratio scaling coordinate and 0.5 ppm in the retiming coordinate. Its success lower bound is above .9994 at zero additional error and above .966 with .5 whitened units independently allowed on each side. The endpoint eccentricity, inclination, sky position and spin are held fixed in this test.

The time cuts in this experiment clip the boundary cell by exposure. The separate [BBO two-week comparison](../bbo/windows) uses a gate on sample centers. Their power fractions, direct-wave allowances and response families should be read within the corresponding experiment.
