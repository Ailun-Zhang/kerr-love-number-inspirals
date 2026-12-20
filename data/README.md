# Figure data

The paper uses the reference grid for illustrations. All quoted model bounds were checked on a second grid.

| File | Definition |
|---|---|
| [mission.csv](mission.csv) | Time remaining in observer days. The columns starting with f and p followed by three indices give the frequency in millihertz and squared signal-to-noise contribution of each of the eight harmonics per epoch. Detector totals are for those eight. The field rho2 includes the full network inventory. The columns short2 and broad2 give the squared distances to Kerr on the eight lines before fitting phases. |
| [smooth_frozen.json](smooth_frozen.json), [equal.json](equal.json) | The extended weights and the three impulses of the short comparison at equal complex static response. |
| [guarantees.csv](guarantees.csv), [thresholds.json](thresholds.json), [duration_clipped.json](duration_clipped.json) | Four-year observation scale, interval guarantees, and late-window limits. The calibrated bound uses both resolutions. |
| [eleven.csv](eleven.csv) | Per-line powers and squared estimator weights for the selected eleven harmonics at 0.05 Hz. The columns are radial order, azimuth, remaining days, inclusion flag, power and squared weight. The polar order is zero. |
| [recovery_reference.csv](recovery_reference.csv) and [recovery_dense.csv](recovery_dense.csv) | Synthetic readings at the mean and statistics of 4096 noisy trials per setting. The 238 case in the seven-line analysis deliberately violates the fitted family. Recompute with [compare_readouts.py](../observation/bbo/compare_readouts.py). |
| [design_reference.csv](design_reference.csv) and [design_dense.csv](design_dense.csv) | The noise and frequency cuts. Count all positive powers for the horizontal axis and use the amplitude cut only in the statistic. Recompute with [cutoff_table.py](../diagnostics/cutoff_table.py). |
| [sweep.csv](sweep.csv) | Millihertz allocation test for the idealized circular comparison. |

The stationary inversion reads the [radial coefficients](../stationary/radial/) directly. Numerical coordinate conventions and the underlying propagation arrays are documented in the [observation modules](../observation/).
