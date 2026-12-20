# How much of the signal can small changes to the orbit remove?

Run the following from this directory. Python 3.12 and NumPy 2.4.6 were tested. No external code or data is required. Keep assertions enabled.

~~~sh
python -B verify.py
~~~

The test uses seven resolved BBO harmonics of the fixed source-frame $46666.7+1.4\,M_\odot$ example at 1 Gpc, with the original 0.2 Hz instantaneous mask. The two retained input sets are called reference and dense. The detector-frame masses equal the source-frame masses multiplied by $1+z$, with $z=0.20363574$ in the reference cosmology. We compare the **phase response** at fixed observed powers. The mean is the complex exponential of a phase that is affine in the trial source offsets. It is evaluated with its full periodicity.

Each reference and alternative may have independent constant phases per harmonic. The relative phase clock can range over $[-100,100]M$. The allowed source-coordinate **differences** in endpoint eccentricity, cosine inclination, spin, log primary mass and log mass ratio are each at most $20\times10^{-6}$. This includes the difference between two independent boxes of radius $10^{-5}$. The measured grid-carrier mismatch is assigned a relative coefficient of magnitude at most one. This is a model for a specific numerical error direction. It does not cover unknown waveform errors. Power weights and observation masks are held fixed. No orbital-parameter Hessian or direct radiation is included in this distance calculation.

## Logical check

For the c200 signed returns, expand the supplied corrected phase polynomial around $\lambda=1/2$, with $t=2\lambda-1$. Retain its constant and linear terms. The sum of the centered weighted norms of the other coefficients plus the tabulated error allowance bounds the omitted signal norm by .000301. This uses $|\exp(ix)-\exp(iy)|\le |x-y|$. Per-harmonic constant parts can be absorbed into the arbitrary initial phases.

Suppose the phase-response distance were at most 8.20. Then the degree-one surrogate would have distance at most $U=8.20+\text{allowance}$. For each active point with amplitude $a_i$, the principal phase error obeys $|r_i|\le b_i=2\arcsin[U/(2a_i)]$. The code verifies that $a_i>U/2$ everywhere. On each harmonic, for consecutive active points, the largest change of the unwrapped phase over the whole box plus $b_i+b_{i+1}$ is strictly less than $2\pi$. Hence the phase branch cannot change along that harmonic even across a mask. An unknown integer multiple of $2\pi$ remains part of the constant phase.

The squared distance is therefore bounded below by a weighted linear residual with weights $a_i^2[\sin(b_i/2)/(b_i/2)]^2$. First eliminate the constant per line using the new weights. Orthogonally project out the clock and the five physical columns with unbounded coefficients. Relaxing the box here can only lower the minimum. Solve the remaining two-dimensional least squares over the grid error and chirp coordinates by checking the unconstrained optimum and the edges, and apply a convex first-order bound as a final check. The resulting minimum is above U on both grids for both signs, contradicting the hypothesis.

For c238 we give explicit allowed coefficients at $\lambda=1$. The true complex signal with optimal line constants attains distance below .707 on both grids for both signs, whether using the first orbital variation or the reciprocal-speed and retiming sensitivity check. No claims about a global c238 optimum, other response shapes, full likelihood or detection probability are made.

## Inputs

Each NPZ contains W for the joint squared amplitudes, J for the active integer triples in radial, polar and azimuthal order, and Omega for the dimensionless geodesic frequencies. D gives the difference in the three orbital angles between the opposite Kerr grid and this reference evaluated at the same time. A has shape (501,3,5). It maps each coordinate in units of one part per million to a change in the three orbital angles. The primary clock coefficient multiplies Omega without that scaling. corrected contains the c200 angular response coefficients in increasing powers of the chirp parameter. radius is their upstream remainder. ang238 and corr238 are the c238 angular means at the positive chirp endpoint. fit238 stores the trial coefficients in order clock, five coordinates, grid. The first array index on the two returned solutions is 0 for the positive sign and 1 for the negative sign.

The SVD check removes constant phases, the clock and D in the original white metric. Each singular-component radius is the sum of absolute values in one row of $\Sigma V^\top$. The worst residual after removing a given number of singular directions is evaluated at all 32 vertices of the unit box. Multiply by 10 for a 10-ppm box. These are radii for linear phase perturbations. Their use as bounds on complex displacements is conservative.

All floating-point comparisons and upstream numerical inputs have finite precision. These are reproducible checks within a declared finite model.
