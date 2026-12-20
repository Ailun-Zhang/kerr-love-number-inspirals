# Observation calculations

[Alan Zhang](https://orcid.org/0009-0000-1187-0755) · [Input sources and attribution](SOURCES.md) · [File checksums](SHA256SUMS.txt)

These calculations ask whether a synthetic inspiral can constrain a stationary tidal response. All carrier powers, phase changes, noise realizations and receiver outputs are computed. **No measured detector strain is used.** The confidence statements refer to the calibrated finite experiments specified here.

## Run an observation check

Use Python 3.12 with the versions in [requirements.txt](requirements.txt). The examples assume a terminal in the **observation** directory. If the packages are already installed, the verification is offline. Otherwise install them into a Python environment with **python -m pip install -r requirements.txt**.

~~~text
python -B verify.py
~~~

This checks the file digests and runs both experiments, the two time-window tests, the equal-SNR comparison and the analytic controls. A successful run ends with **PASS**. Python assertions must remain enabled. Use **python -B verify.py --hash-only** for a standard-library check.

| Purpose | Command |
|---|---|
| Decihertz receivers and counterexamples | python -B verify.py --part bbo |
| Reproduce the recovery comparison, 4,096 synthetic noise draws per case | python -B verify.py --part figure |
| Four-year bounds, time cuts and nuisance parameters | python -B verify.py --part four-year |
| Single-frequency cancellation and direct circular torque | python -B verify.py --part controls |
| All numerical checks, including full score and overlap reconstructions | python -B verify.py --full |

Append **--full** to either experiment to restrict the longer calculations to that experiment. The full decihertz run includes every local Gram matrix, both tapered designs, the high-order control, the recovery tables and additional simulated signals. The full four-year run revisits all support partitions, fitted contrasts, response budgets and coherence comparisons. Allow several minutes for the larger computations. Execution times depend on the machine. The verifier runs one script at a time and checks that the supplied files are unchanged.

## Find a result

For a procedure with 95% uniform coverage, **Kerr success** is the probability under Kerr that the entire reported interval is contained in [0.95,1.05]. Coverage instead concerns the true stationary ratio under each admitted response. A constructive lower bound uses a specified reader. A converse bounds every valid procedure by exhibiting allowed alternatives. The table uses conservative rounding on each grid separately.

| Calculation | Result to compare | Files |
|---|---|---|
| BBO, 0.20 Hz, one known response profile | Seven-line success above 0.9966. Admitting the second profile changes the inference. | [Reader](bbo/README.md), [signs and coverage](bbo/METHOD.md) |
| BBO, 0.05 Hz, two profiles | Eleven-line success above 0.9994. A tapered receiver projecting up to 32 neighbors gives above 0.963. | [Two-profile calculation](bbo/joint/PROOF.md), [line overlap](bbo/overlap/receiver_notes.md) |
| Same eleven labels and carrier SNR | Keeping the low frequencies with additional noise gives above 0.975. Raising the edge to 0.09 Hz gives at most 0.05 under the independent unit error budgets. | [All positive-power rows](bbo/equal_power.py), [table](bbo/tables/equal_power.json) |
| Last fourteen detector-frame days, equal nominal SNR | The selected eleven retain 94.52% of carrier power. All available positive-power rows retain 93.55% with their own denominator. | [Window definitions and witnesses](bbo/windows/README.md) |
| Four-year network, calibrated half-width 0.5 M | Success above 0.9851 for the specified short-return family | [Support and score bounds](four_year/short_return/README.md) |
| Four-year network, half-width 49 M | Worst-case success below 0.125 at an admitted gain of 0.95 | [Smooth response](four_year/response/METHOD.md), [gain and duration](four_year/comparison/README.md) |
| Time, phase and orbital calibration | Cross-grid injection, six coherent segments, late cuts, physical mass changes and local phase derivatives | [Four-year guide](four_year/README.md) |
| Analytic comparisons | One-frequency cancellation thresholds and a separate two-band circular torque example | [Single frequency](controls/single_frequency), [direct torque](controls/circular_torque) |

## Read the data correctly

**reference** and **dense** identify separate orbit resolutions. Each calculation uses one readout grid at a time. The compact source arrays are ordinary NumPy data files. The [BBO data map](bbo/DATA.md) and [four-year data map](four_year/response/METHOD.md) explain their keys. A harmonic is labeled by its radial, polar and azimuthal orders. Both real quadratures have unit Gaussian variance. The frequency, exposure and line masks are part of each experiment.

The scripts start from reduced orbit, return, scattering and instrumental inputs. They check the implications of these arrays and their stated error budgets. Reconstructing the raw Kerr solutions, allowing arbitrary changes of source parameters, modeling additional harmonics or establishing an actual detector's foreground performance would each require further inputs. The simulated examples carry no event-rate or mission-performance claim.
