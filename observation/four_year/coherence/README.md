# What survives a loss of phase coherence across resonance windows?

This diagnostic reads the [four-year response tables](../response). It uses the 481 unmasked epochs in six disjoint segments. It holds all Kerr weights and sampling fixed. The baseline trajectory and calibrated phase responses come from response. No new data, transient self-force, or mission time series are introduced.

## Reproduce

From this directory, give the path to an existing response directory. Python 3.12, NumPy 2.4.6 and SciPy 1.17.1 were tested. Keep assertions enabled. The first script only reads the supplied files. The replay writes temporary tables and compares the regenerated fitted distances with the included CSV files.

~~~sh
python -B early_only.py ../response
python -B replay.py ../response reference
python -B replay.py ../response dense
~~~

The early-only calculation directly integrates a two-tap kernel using binomial weights on the archived lag coefficients. The longer script reconstructs all 88 entries on each grid, including the fits. It checks residuals by evaluating the actual complex means after optimizing and tests the geometric projection on a synthetic set of phase shifts. It reads only modes, lag and age inputs in response/data. The exact source wave and the upstream interpolation-error ledger are inputs.

## Observation and four explicit returns

All quoted distances use A=1, chirp coefficient 1, dimensionless primary mass units, and the phase change from the first orbital variation. Direct transmitted radiation is excluded from the deterministic table. For the early-only probability bound it is charged separately. The first two returns have identical static complex amplitude, delay center 200 M and the same total variation to numerical accuracy.

| Name | Delays and real weights | Static ratio |
|---|---|---:|
| short | (199.5, +.040810831370640344), (200, +.002156745884225028), (200.5, −.05593279690658219) | .947419653 |
| long | Positive broad spline of the primary paper, supplied in the modes file | .947419653 |
| early | (181.5, +.04385), (182.5, −.05615) | 1.050215003 |
| stress | (249, −.04546), (250, +.05139) | 1.050016277 |

The last two kernels were chosen after screening two-tap directions. They establish examples, not optimality. The first 106 epochs are common to both grids.

Let the unit-amplitude harmonic weights be $w_{ih}$, the relative phase $\psi_{ih}$ and $\omega_{ih}$ the instantaneous frequency. For a segment and a harmonic define $W=\sum_i w_i$, $Z=\sum_i w_i \exp[i(\psi_i+\omega_i t)]$. The objective D is the square root of the sum of $2(W-|Z|)$, after minimizing a constant phase in each permitted block. This retains the full phase exponential. All relative clock and mass columns are **added to the alternative mean**. Independent clocks lie in the interval [-100,100] M.

## Reading the files

Each profile CSV lists D, any computed lower endpoint, and contributions D1 through D6. For the first-only fits only D1 is defined. All six epoch groups have the same masks in chronological order. “eight” denotes the eight selected carrier harmonics. “all” denotes 2051 or 2120, excluding extra zero-carrier amplitudes. Segment norms add in quadrature.

| Fit | Nuisance freedoms |
|---|---|
| global | One constant per harmonic and one common clock |
| reset | One constant per harmonic per segment and one shared clock within each segment |
| mass | reset plus the two linearized mass directions |
| jump | global plus mass and five continuity-preserving jumps in two shape coordinates and a time displacement |
| post | mass plus two shape directions after each cut, with their propagated effects retained |
| allshape | post plus two initial shape directions |
| firstmass | First segment only, clocks and mass, shapes fixed |
| firstshape | First segment only, clocks, mass and initial shape |
| contrast | Norm after orthogonal removal of the reference amplitude in each block |
| poly1, poly2, poly3, poly6 | Norm after restricting each geometric contrast to the corresponding number of nonconstant orthogonal polynomial directions |

Each coefficient CSV gives the fitted weights. dt0 through dt5 are the six clocks. dT denotes the global clock. s and h multiply the phase and retiming columns in units of one part per million. Bounds are 4.5 and 0.5, respectively. The h column is the local linearization of the age shift, not a full retimed orbit. A j-axis coefficient jN_0 or jN_1 changes the archived first or second shape variable by the quoted number times $10^{-6}$ in its native coordinates. jN_2 is a displacement of the time-at-fixed-semilatus-rectum label in units of M. N=0 is the start, while N=1 through 5 correspond to radial-to-polar frequency ratios 4/5, 3/4, 2/3, 3/5 and 1/2. Shape shifts were capped at $10^{-4}$ per event and time displacements at 100 M for a stress test. No distribution of resonance sizes was assumed.

During replay the temporary arrays carry each signal's three-angle perturbation under keys such as short_g, the fitted phase offsets under short_all_reset_phase or short_all_jump_phases, and the per-line norms or per-segment line norms. A fit of mass or shape outputs its coefficients as weights alongside labels. Nonzero weight is required for a phase to be identified. The fitted phases on zero-power blocks are conventional.

## Numerical status and interpretation

For global, reset, contrast and polynomial rows the scalar clock minima use a subdivision bound. If a clock interval has length $\Delta$, each squared distance is bounded below by its smaller endpoint value minus $B\Delta^2/4$. For the first three objectives B can be the sum of $w(\omega-\bar\omega)^2$ over all blocks in the interval. The polynomial projection uses a second derivative norm bound. Numerical lower endpoints in the CSV refer to the retained phase tables and ordinary floating-point arithmetic. They include no full-trajectory truncation proof.

Mass and shape rows start with bounded least squares on the unwrapped phase and iterate on the periodic objective using quadratic majorization. The reported phase distances are feasible upper bounds on the minimum. A small value supplies a concrete ambiguity. A large value alone does not exclude other fits. The coefficients for the shape jumps propagate the two homogeneous solutions in age_*.npz. Time and phase constants are matched at each crossing so the physical phase is continuous in jump rows. The reset rows deliberately permit additional arbitrary slips.

For the geometry-only rows a weighted QR in rescaled log semilatus rectum contains a constant and nonconstant polynomials. Only nonconstant directions are used. At the correct clock, arbitrary constant phases cancel exactly for the Kerr mean. With the complete orthogonal complement the squared norm is $W-|Z|^2/W$. This is between one half and one times $2(W-|Z|)$. A retained projected mean norm does not by itself determine the power of a noisy test.

The early-only upper bound uses one allowed alternative, with the first segment alone. Even if initial phases are restricted to three physical-angle shifts, the whitened mean separation stays below 0.78415 before adding 0.187 for the archived phase remainder and 0.18 for direct radiation. Under the stated Gaussian experiment a 95% covering interval then has Kerr narrow-report probability less than 0.311 at true clock zero and unit gain. The independent-phase case is below 0.293. The supplied Wolfram file checks the static ratios and the normal-CDF conversion. These ceilings do not apply to the longer record.
