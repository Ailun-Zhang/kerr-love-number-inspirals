# What survives in the last fourteen days?

Run in this directory with NumPy and SciPy.

~~~text
python -B selected_lines.py
python -B all_lines.py
~~~

All results refer to computer-generated complex harmonic measurements. The code uses the [calibrated inputs](../DATA.md). It does not fit detector data.

**Eleven selected harmonics.** The first script retains the 2,527 rows centered in the final fourteen days out of 3,598 eligible rows with amplitude at least 12. The selected record retains 94.52% of the original squared carrier norm and 15.80% of the original contrast's squared weights. The display rescales means and physical errors by 1.028582. With no optional mean error the two signed alternatives yield an upper bound below .377 at unit gain. Outward constants for the half-difference, midpoint and remainder are 1.992, .0905 and .032. The last number includes an orbital allowance of .003.

For the negative alternative the nominal separation is below 1.930. Shift Kerr by .999 in the direction of this nominal displacement and move the alternative to the same point. With direct and orbital contributions included the required alternative shift is below .963. This leaves enough room for the physical contributions under a unit budget. With independently allowed deterministic errors the two Gaussian distributions can coincide. Uniform 95% coverage then bounds the probability of reporting an interval inside [.95,1.05] at this Kerr point by .05. A control also includes every positive-power row on these eleven labels. Each version uses its own full-record power as denominator.

**Every positive-power row on the available carrier grid.** The second script checks the distinct all-label comparison below. The optional [Wolfram Language calculation](all_lines.wl) checks the Gaussian bounds with outward constants using 65-digit inputs and 160 bisections. Compare the output with [the reference table](all_lines.json).


| Lower frequency | Full-period reference power retained | No extra mean error at A=1 | No extra mean error at A=.95 | Unit budget at A=1 | Unit budget at A=.95 |
|---|---:|---:|---:|---:|---:|
| 0.05 Hz | 93.55% | <.761 | <.699 | <.209 | <.197 |
| 0.10 Hz | 98.78% | <.513 | <.447 | <.102 | <.099 |

In each column the statistic is an upper bound on the probability of reporting an interval wholly inside [.95,1.05] under an allowed Kerr mean, for any interval with at least 95% coverage over the specified model. If the experiment allows gain .95, that particular row also bounds the minimum success over all allowed gains. The unit-gain column permits a comparison at identical actual and nominal reference SNR. These are upper bounds. No optimality or achievability claim is made.

## Data space and normalization

Use the same detector-frame masses as the reference BBO example, an inclination-RMS source, the same sampled inspiral, and independent unit-variance real and imaginary noise in each resolved harmonic row. Each readout uses every positive-weight cell on the archived carrier grid. No amplitude cut is imposed. All 2,051 or 2,120 labels are examined, including polar harmonics and negative radial orders. At 0.05 Hz there are 609,580 cells on 2,002 active labels on reference, and 631,097 on 2,071 labels on dense. The grids are analyzed separately.

For each lower edge the code evaluates the 38-knot carrier intensity by PCHIP at the original epochs and uses the same effective spectrum
$$
 S(f)=\tfrac58(2\cdot10^{-49} f^2+4.58\cdot10^{-49}+1.26\cdot10^{-51}f^{-4})
$$
up to 10 Hz. Exposure times, nominal frequencies, the original gaps and reference trajectory stay fixed. The reconstructed powers are checked against both the eleven-line table at 0.05 Hz and the full sparse readout at 0.20 Hz. The observation keeps epochs whose centers are within 14 detector-frame days of the model endpoint. The adjacent centers lie at 14.03996 and 13.89390 days. There is no fractional clipping of the preceding cell. The original record spans 82.06388 days. The endpoint precedes plunge.

Define $\rho_0^2=\sum W_{ih}$ on the complete record at the same edge and $\rho_{14}^2$ on its last fourteen days. Multiply all short-window strain amplitudes and their physical error radii by $g=\rho_0/\rho_{14}$, retaining the reference noise variance. At 0.05 Hz the reference values are 10,122.85, 9,790.73 and 1.033922. The full-scale reference level exceeds the 9,126.63 of the original eleven selected lines. This scaling is a signal-strength comparison at fixed detector-frame masses. The separate calibrated gain $A$ multiplies both means and budgets. The global unit error allowance remains $A$ in whitened units. If that allowance scaled up by g, the constructed perturbations would still be feasible.

## Same two returns and a small set of nuisance parameters

The source, sign, tap transform and response law are those of the 0.05 Hz two-profile experiment in [the observation method](../METHOD.md) and [the response bound](../joint/PROOF.md). Use the two coefficient pairs $(.02,.96)$ and $(-.02,-.90)$, both satisfying $|\alpha|+|\beta|\le1$, the same spin .8, and sweep parameter $\lambda=1$. Mixing may occupy the full union of the individual supports. The static ratios are .94844415149 and 1.05094550234. Even an outward .00063 uncertainty leaves both outside [.95,1.05]. The physical spin and the intergrid interpolation fraction do not vary.

The Kerr offsets are all zero. On each alternative, constant phases are linked by three initial orbital angles. One clock and four phase derivatives for final eccentricity, final inclination cosine, log mass and log mass ratio complete the witness. The largest derivative coordinate is less than .062 ppm and the clock offset is less than .04 M. Exact rounded values are in **P05** and **P10** at the top of all_lines.py. Each frequency edge has one fixed table reused on both grids. No data-dependent fit occurs. Free phase origins on each line allow these linked choices. The physical derivatives are treated only as additive phase coordinates, with emission, losses, static response and exposure fixed at the reference orbit.

Build the two nominal mean differences $y_\pm$ from Kerr at unit gain with the full complex exponential. The $j$-th mixed polynomial block has coefficients $C_i$, $0\le i\le j$. Repeated adjacent contraction $C_i\gets\beta C_i+\alpha C_{i+1}$ evaluates $\sum_i\binom ji\alpha^i\beta^{j-i}C_i$. The sweep coefficients sum at unit sweep. This uses the supplied degree-eight phase polynomial, including the specified reciprocal correction. The residual of the corrected registered response is charged separately.

| Edge | Negative distance | Half-difference | Midpoint | Direct | Orbit | Combined |
|---|---:|---:|---:|---:|---:|---:|
| 0.05 Hz | <2.472 | <2.552 | <.117 | <.176 | <.003 | <.179 |
| 0.10 Hz | <2.016 | <2.081 | <.096 | <.172 | <.002 | <.174 |

The fundamental phase uncertainty per component is the sum of **loss**, **trunc** and **section**. Its harmonic bound is their dot product with $|J_h|$. Multiply by $g\sqrt{W_{ih}}$ and sum the squares over all retained cells. The chord is bounded by the phase difference. Direct radiation uses the per-epoch **direct_sum** input from joint/stress for the full retained scattering set, 1,741 or 2,023 labels. It sums absolute line bounds, including any direct-only channels. Thus taking its Euclidean norm across independent epochs bounds the resolved readout. Multiply that norm by g. The same 0.05 Hz envelope overestimates the contribution after cutting to 0.10 Hz. These budgets include the retained scattering calibration only. The script does not recompute scattering, frequency quadrature, or source gradients from field equations.

## The two upper bounds

Let $E$ be the event that the reported interval is wholly within [.95,1.05]. Under either actual alternative the probability of E is at most .05 by coverage. Denote by $s,e,d_-,r$ the respective upper bounds on the half-difference, midpoint, negative distance and combined error.

**No optional error.** The two actual means differ from their polynomial centers by at most $Ar$, including all direct and orbital effects. Gaussian translation gives a bound $a=\Phi(\Phi^{-1}(.05)+Ar)$ on the probability of E at either center. Relative to the midpoint distribution, the likelihood ratio of their equal mixture is proportional to the hyperbolic cosine of the coordinate along the half-difference. A centered strip therefore maximizes the midpoint probability at fixed mixture probability. Solve
$$
 \Phi(v-As)-\Phi(-v-As)=a .
$$
The midpoint probability is at most $2\Phi(v)-1$. Translating once more from the midpoint to Kerr gives the upper bound $\Phi(\Phi^{-1}(2\Phi(v)-1)+Ae)$. The strip widens monotonically in the separation, so the rounded constants suffice.

**Independent unit mean budgets.** Use only the negative witness and put $u=y_-/\|y_-\|$. Add $+.999 A u$ to Kerr and $-.820 A u$ to the alternative. The latter has at least .180 A remaining for the direct wave and orbit errors. Even if all physical errors count against the same budget, $.820+r<1$. The actual distance is at most $A(d_- -1.819+r)$, since $\|y_-\|>1.819$. The Gaussian two-point bound is $\Phi(\Phi^{-1}(.05)+A(d_- -1.819+r))$. This construction needs adversarial additive shifts allowed independently under the two hypotheses. A shared calibration constraint or a deterministic error with only specified directions would require a new argument.

## Comparison and limits

The complete 0.05 Hz record already has a success certificate above .99943 on its selected eleven-line subrecord at b=1. In an ideal extension by additional resolved rows with consistent marginal distribution and a unit total budget, that reader can ignore the new rows. The last fourteen days in this supplement grant *more* labels and renormalize to the full all-line SNR. A converse still holds. The eleven-line retention of 94.52% uses its own power denominator and the original amplitude mask. The corresponding all-line fraction is 93.55%. The two-week result at 0.10 Hz uses its own normalization. No full-duration upper at 0.10 Hz is inferred.

The result covers the finite positive-power inventory in the overlap/carrier tables, with azimuthal orders through eight. A separate emitted-carrier extension through order 18, extra driving terms, the physical chirp of perturbed parameters, real-data line blending and a detector with correlated or additional observations lie outside this experiment. Only the stated independent complex noise convention and phase-label model are used. Numerical checks are in double precision with conservative reported constants. The checks are conditional on the supplied response and error arrays.

