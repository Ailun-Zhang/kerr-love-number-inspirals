# Displaced Kerr carrier and response check

Run from this directory with Python, NumPy and SciPy. Leave assertions enabled. The checker uses only the supplied files.

~~~sh
python -B verify.py
~~~

The script verifies its input hashes, solves for the changed orbital age at each reference time, rebuilds the gated amplitudes, projects onto the reference angular basis, and reproduces the rows of results.csv. The signal estimator is independently constructed with a singular-value decomposition. The supplied source arrays are reduced outputs of the orbital and scattering calculations. This package does not solve a Teukolsky equation or rerun the scattering kernels.

## Scope

There are eight displaced trajectories. Their three-letter labels encode changes to endpoint eccentricity, cosine inclination, and dimensionless spin, in that order. Each letter p or m adds or subtracts $10^{-5}$. Each trajectory is evaluated at four independent combinations of log primary mass and log mass ratio, also shifted by $\pm10^{-5}$. The 128 result rows combine these 32 physical labels with two viewing conventions and two preselected masks. Within each row the reported maximum covers clock shifts of −50, 0 and +50 mass units. Response diagnostics also maximize over both signs and chirp coefficients 0, 0.5 and 1.

The calibrated observable uses the common source-frame example $46666.7+1.4$ solar masses, distance 1 Gpc and the 0.2 Hz reference cutoff. Blocks are identified from the original predicted powers. Each used point has nominal whitened amplitude at least 12. The ideal and excised masks are supplied. The fixed-view calculation is a selected viewing direction with an averaged antenna power. RMS is an angular power average. Neither is an observed strain stream.

## Inputs

- orbits.npz holds 21 samples of the baseline and each displaced trajectory, the original full reference clock knots, the 207 retained observation times and their phase and power calibrations. The unperturbed carrier quantities T0 and P0 have the usual factor of mass ratio included. The fi array already counts the two reality partners. The sph array stores spherical angular coefficients of the retained complex emission, and pol stores plus and cross coefficients. The missing scalar angular power is recorded separately. Polarization extrapolation to missing modes is not implied.
- shifts.npz stores the reference returned phases and their differences under the displaced source. The delta array is ordered by trajectory, mass pair, chirp, sign, response profile, observation time and fundamental phase. Mass pairs run over the Cartesian product of (-10,+10) in log primary mass and log mass ratio in ppm. The chirps are 0, 0.5 and 1. The positive sign is first. Profiles are centered at 200 and 238. The cap array is ordered by trajectory, mass pair, viewing convention, mask, profile and bound type. Its final coordinate gives the universal total-variation allowance and then the profile-specific outgoing-wave allowance. The t and q arrays hold the response tap delays and signed weights in this file.
- source_accuracy.csv and force_accuracy.csv give the per-trajectory source and scattering diagnostics. Small harmonics have been truncated. The last-resolved angular-mode and frequency-mode fractions are checks on the last included terms. They do not bound an unknown infinite tail.

## Definitions and interpretation

At common observer time the shifted scaled age satisfies $T'(u')=\exp(\Delta\ln q-\Delta\ln M)T(u)$, where the prime labels the new model. The code applies the differences between identically truncated trajectories to the original full reference. It reconstructs the differences from clock slopes and fundamental frequencies with fifth-degree splines and Gaussian integration. The carrier phase correction is compared with five independently calibrated derivative columns and a frequency-linear clock. The physical clock multiplies the shifted dimensional frequency.

The returned phase arrays include the response of the measured new angular modes at the shifted corotating frequencies, new time derivatives, updated geodesic maps, reciprocal inspiral-speed change and an implicit retiming step. The homogeneous shape-to-shape propagator and the logarithmic time-slope derivative retain their reference calibration. The arrays reflect a partial update of the first orbital variation. They are not a full re-solve of the perturbed nonlinear inspiral.

A constant phase is removable within each harmonic. The code removes one such value, so the residual phase norm is an attained allowance. It uses $|\exp(ix)-1|\le |x|$ when reporting a conservative angular cost. With actual gain $g$, the squared scalar displacement is at most $(1-g)^2+g x^2$ in units of the squared reference amplitude. The combined column also includes the recovered orthogonal polarization change and then adds the outgoing-wave allowance. The floor-and-direct column instead allows an arbitrary per-row gain at least 0.95 before the change, and charges a possible decrease through that floor. Reported strength errors do not include unknown direct-wave phases or noise.

The c200 reader is calibrated to the c200 response family only. The c238 columns demonstrate a failure under misspecification even though their static targets coincide at the reference spin. The c238 mismatch is not part of the c200 uncertainty allowance. These checks are numerical corner diagnostics. They do not certify the physical continuum of source parameters, actual orbital resonances, post-adiabatic corrections or coverage outside the declared statistical model.
