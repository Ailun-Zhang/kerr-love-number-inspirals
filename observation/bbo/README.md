# Decihertz observation

[Assumptions and sign conventions](METHOD.md) · [Data map](DATA.md) · [Sources](../SOURCES.md) · [Fourteen-day comparison](windows/README.md)

This directory contains synthetic Gaussian observations of numerically computed harmonic carriers. Every input is calculated. No measured detector strain is used. The two grids are called **reference** and **dense** and are analyzed independently.

Use the [pinned environment](../requirements.txt). Run these commands in this directory with Python assertions enabled.

~~~text
python -B verify.py
python -B compare_readouts.py
python -B equal_power.py
python -B matched.py
python -B windows/selected_lines.py
python -B windows/all_lines.py
python -B verify.py --full
~~~

The first command checks both calibrated readers, both tapered designs, the full 0.20 Hz array and the six-line deletion. The second reproduces the plotted [reference](tables/recovery_reference.csv) and [dense](tables/recovery_dense.csv) Monte Carlo tables in memory. It runs 4,096 synthetic noise draws per case at unit gain and unit sweep. The ten cases per grid compare the two signs of each profile and a null signal with the seven-line and eleven-line readers. The 238 M profile deliberately lies outside the seven-line calibration. Empirical coverage in that case is a diagnostic of misspecification.

## Equal carrier SNR on all eleven lines

The [main equal-power comparison](equal_power.py) holds the source and eleven harmonics fixed. Both designs include **every positive-power row**. One removes frequencies below 0.09 Hz. The other retains the 0.05 Hz edge and multiplies the power spectral density below 0.20 Hz by approximately 1.447399. On the reference grid the 2,983 high-cut rows and 4,446 wider-band rows each give a total carrier SNR of 7,613.54.

Only the wider-band statistic applies the amplitude threshold of 12, using 3,534 rows. It certifies Kerr success above .975. The high-cut converse permits every one of the 2,983 rows. Its upper bound is .05 with independent unit error budgets and below .379 with physical errors alone. The [full comparison](tables/equal_power.json) stores this calculation in the **positive** branch. The **gated** branch measures SNR after the threshold in both designs.

The [thresholded control](matched.py) independently solves the latter matching equation. Its reference-grid PSD multiplier is approximately 1.447351, its [matched SNR](tables/matched.json) is 7,611.72 and the two thresholded records have 2,135 and 3,534 rows. These values should be compared only with the **gated** branch.

## Windows and additional checks

The two window scripts check explicit alternatives on the last fourteen detector-frame days. The last command also rebuilds exposures, injected records, sweep and strength bounds, local Gram matrices and the extra emitted-carrier control through azimuthal order 18. It can take several minutes. A smaller worked example is available via **python -B example.py --noise**.

For the calibrated phase model, the nuisance coordinates are the common clock, independent harmonic origins, the measured difference between numerical grids and the five derivatives of phase with respect to terminal eccentricity, terminal inclination cosine, spin, log primary mass and log mass ratio. The archived derivative arrays are per part per million. The [orbit fit](diagnostics/orbit_fit) and [displaced source checks](diagnostics/displaced_orbits) give additional diagnostics at 0.20 Hz.


## Probability conventions and reference values

A **success** means that the entire reported interval lies in $[0.95,1.05]$ under Kerr. **Coverage** means that the reported interval contains the true static ratio throughout the stated family. These are different probabilities. The bounds below use both numerical grids separately and round conservatively. All use relative global error radius $b=1$, minimum nominal row amplitude 12, gain at least 0.95, a phase-only clock offset up to $50M$, and the five calibrated phase-derivative labels within ±10 ppm. All real and imaginary noise components have variance one.

| Prescribed reader | Complex rows | Coverage lower bound | Kerr success lower bound |
|---|---:|---:|---:|
| 0.20 Hz, seven resolved lines, known $200M$ profile only | 854 | 0.95112 | 0.99665 |
| 0.05 Hz, eleven resolved lines, signed two-profile family | 3,598 | 0.95105 | 0.99943 |
| 0.05 Hz, tapered, 32 neighbors, ordinary contrast | 2,466 | 0.95109 | 0.96309 |
| 0.05 Hz, tapered, 14 neighbors, leakage-aware contrast | 3,126 | 0.95107 | 0.95453 |

The 0.05 Hz lower edge is an optimistic low-frequency extension of the 0.20 Hz design scenario. The eleven labels and the admitted response family also change between the two main experiments. The [gate scan](tables/sensitivity.csv) varies the low edge or the added PSD with the eleven-label construction held fixed.

**Limits on any procedure with uniform 95% coverage.** A fixed counterexample gives an upper bound on worst-case Kerr success over any family containing the specified Kerr and alternative means. These negative statements have their own observation spaces.

| Observation and admissible alternatives | Result |
|---|---|
| Seven selected lines at 0.20 Hz, also admit $238M$ | The positive full-strength profile at zero sweep lies within $0.749+0.018<1$ of a Kerr mean after allowed shifts. The Kerr error ball can contain that alternative mean. |
| All 2,051 or 2,120 archived labels at 0.20 Hz, ideal resolved rows | Success **below 0.179** for a family including both signs of the $238M$ witness. The witness argument uses two distinct alternative means. |
| Same reference-grid check, adding only the emitted-carrier readout for $m=9,\ldots,18$ | Supplemental upper bound **below 0.210**, with the original driving and direct-return inputs unchanged. |
| 0.05 Hz ideal eleven reduced to six by retaining only $n\le2$ | Success **below 0.837** when each hypothesis independently allows the relative unit error ball. These six retain 96.14% of the selected eleven's carrier power. |

The code checks finite calibrated waveform and error arrays. It does not re-solve the Kerr scattering problem, produce a full continuous detector time series, or establish that real data meet the error budgets. No measured detector strain or source population is used. A successful replay verifies these conditional calculations. It establishes neither astrophysical occurrence rates nor a result for all delayed-return kernels.
