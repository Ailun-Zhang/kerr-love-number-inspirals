# Data and code map

The two suffixes reference and dense identify different discrete source calculations. Rows within a selected complex vector follow the ascending epoch-major order of the Boolean mask. A line is a triplet $J=(n,k,m)$. Frequencies in phase columns are dimensionless angular frequencies. The clock is in units of the redshifted primary mass. The five labels in the arrays X are ordered $e_f,\cos\iota_f,\chi,\ln M,\ln q$ per $10^{-6}$ increment. Powers W are calibrated signal powers. Use their square roots for the reference amplitudes. A separate nominal scalar gain multiplies the signal and its relative mean-error budget.

## Read the results

| Claim or question | Replay and saved table |
|---|---|
| How does the seven-line reader behave? | [Reader](meter/meter.py), [risk by calibration](tables/risk.csv), [registered injections](tables/injections.csv) |
| Does the center-200 approximation hold between tested strengths? | [Continuous argument](meter/continuous/PROOF.md), [24 bound rows](meter/continuous/bounds.csv), [sampler](meter/continuous/sampler.py) |
| What happens for a shape with the same static return? | [Challenge](meter/challenge.py), [matched and changed shapes](tables/shape_comparison.csv) |
| Which full-array means give the .20 upper limit? | [Fixed witnesses](full_alternative.py), [two grids and both phase laws](tables/full_alternative.csv), [extra carriers](tables/high_extension.csv) |
| Is the eleven-line measurement valid on the signed diamond? | [Mixed controls](joint/PROOF.md), [orbital envelopes](tables/joint.csv), [decision bounds](tables/mixed_risks.csv), [noise tests](tables/mixed_samples.csv) |
| What is the cost of omitting high radial sidebands? | [Comparison](sidebands.py), [six- and four-label results](tables/sidebands.csv) |
| How does the real local receiver handle contamination? | [Overlap derivation](overlap/receiver_notes.md), [statistical stresses](tables/taper.csv), [interval readers](tables/taper_reader.csv), [injections](tables/taper_injections.csv) |
| Do records with the same total carrier norm contain the same information? | [All positive-power rows](equal_power.py), [equal-power table](tables/equal_power.json), [thresholded control](matched.py) |
| How do the empirical intervals change for the two profiles? | [Seeded comparison](compare_readouts.py), [reference](tables/recovery_reference.csv), [dense](tables/recovery_dense.csv) |
| What changes if only fourteen days are available? | [Window conventions](windows/README.md), [selected lines](windows/selected_lines.json), [all carrier labels](windows/all_lines.json) |
| Which cutoff or additional noise assumptions matter? | [Sensitivity scan](gate.py), [certified phase lifts](tables/sensitivity.csv), [inconclusive cases](tables/no_lift.txt) |

The two tapered tables have different display reserves. The interval reader uses an added $10^{-5}$ deterministic score guard. The independent stress calculation uses $10^{-6}$ and also displays an optional tighter secant-variance check. The headline numbers use the interval reader with the larger guard and ordinary rowwise variance comparison. In the mixed-risk table, epoch and pair are older rectangular conditioning diagnostics. They do not include the weaker unmodeled lines accounted for by the tapered cases.

## Arrays

- **meter/receiver_*.npz** contains the seven-line experiment's eight nominated labels, weights, phase-derivative data and fixed odd midpoint. Label 003 is inactive. The nominal amplitude cut is applied after any contraction. The gamma-dependent phase and interpolation data live in **meter/continuous/continuous_*.npz**. The changed-shape challenge contains both signs and $\lambda=0,1$ in a separate table.
- **signals/receiver_*.npz** contains the complete-label .20-Hz comparisons. The two axes following the sweep endpoint index in angle and corrected are sign (+, −) and center (200, 238). The sparse indices id identify positive-weight cells in the complete label list J. The direct entries are numerical amplitude caps inherited from the calibration.
- **joint/joint_*.npz** contains the eleven-line table, two target phases, mixed orbital polynomial and error controls, and registered comparison samples. The outputs of [Joint.certify](joint/replay.py) include the maximum continuous score error, adjacent-step guard and angular bias. The two **window_*** and **stress_*** files in the same directory provide frozen deblending arrays, masks, contrasts and direct-readback envelopes.
- **overlap/carrier_*.npz** contains the orbit and source powers needed to reconstruct exposures and the two real local filters. **overlap/high_m.npz** contains the incremental reference-grid emitted harmonics. The original higher-m source summaries in [high_results.json](tables/high_results.json) and [high_m.csv](tables/high_m.csv) use the upstream fitted offsets. Their .20-Hz re-evaluation in [extensions.py](extensions.py) uses the displayed rounded offsets from the complete-array comparison. The difference is smaller than the margins to .570 and .031.

## Verification limits

The short verification checks the supplied mixed-profile envelopes and all input digests, without recomputing the large overlap calculation. The full run additionally checks every active cell of both grids, compares directly integrated real products at selected cells, and replays the higher-m reference-grid contribution. Simulated rows are independently normalized samples after the specified transformation. The tapered tests never inject raw satellite telemetry.

The calculation begins with reduced orbital, source, transfer and remainder arrays. Their numerical implications can be replayed, but their first-principles derivation would require a separate source calculation. These checks run offline with the supplied tables. Optional Wolfram scripts can be run separately in Wolfram Language. Python checks use equivalent numerical expressions.
