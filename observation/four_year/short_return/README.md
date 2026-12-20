# Robust periodic half-width test

This directory reproduces the short-support certificate on either of two numerical grids for the same four-year, detector-frame $10^6+30$ solar-mass inspiral with primary spin $0.8$. No data are fetched. The two calibrated observations are alternatives for the numerical experiment and are never added together.

## Run

Use Python 3.12 and the [observation dependencies](../../requirements.txt). The first command only needs NumPy. Keep Python assertions enabled.

~~~text
python -B check.py
python -B compare.py
python -B replay.py --full
python -B readout.py
~~~

The quick check verifies file digests, the entire support partition and exclusion logic, the aligned phase curve, operator budget arithmetic, recorded minima and independent 80-digit Poisson-mixture risk bounds. The comparison reconstructs both grids' linear responses and checks the norm of transferring them to the other readout. The full replay rebuilds all 192,009 complex scores and tests a Kerr signal with the opposite accumulated carrier phase, opposite matched amplitude and gain 1.05. Omit --full to sample supports only. The final script is an executable interval reader with a noiseless single-pulse control. Full classification in an unfavorable record may be computationally expensive.

## Fixed statistical experiment

The confidence interval must cover the true static ratio on every model with probability at least .95. A success under Kerr places the entire interval in [.95,1.05]. For a half-width .5 M, a real signed measure has TV at most .10 and support in [d−.5,d+.5] for some center between 150 and 250 M. Response uses the prescribed common kernel, each angular channel's own fixed transfer factors and the quadratic delay phase parameter in [0,1]. This experiment does not assume resolved or unwrapped phase estimates from the data.

Each active record contains the complex reference-aligned scalar harmonic amplitude with noise variance one in each real quadrature. The top eight harmonics have 481 active detector-time samples apiece. Keep fixed the sky orientation, polarization convention, noise covariance, harmonic labels, antenna and observation windows. The full experiment may include additional independent readouts. The positive test uses only eight. An arbitrary direct outgoing component has whitened norm at most .18 at unit gain under an alternative, vanishing under Kerr.

For every hypothesis allow its own signal gain $A\in[.95,1.05]$, independent constant phase per harmonic, common clock phase with $|\tau|\le 50 M$, and a carrier offset $\xi D$ with $0\le\xi\le1$. Here $D$ is the other archived grid's accumulated phase at the same physical time minus the reference phase. Cubic Hermite interpolation uses the original angular frequencies divided by the mass ratio as derivatives. A matched amplitude change costs at most .030, and clock-frequency variation costs at most .00021. Charge .031 for both.

The return phase may be any global convex combination of the first-order law and the corrected on-track law on either grid for the same kernel and sweep parameter. On the other grid the active return samples may be paired by index, or transferred to the reference observation times by linear or quintic interpolation. The matched endpoints of the four-year interval are identified. Interpolation is on accumulated phases before exponentiation. A physical metric, source or geodesic is never inferred by mixing the two grid outputs. The corrected law puts all three action-loss increments through the velocity Jacobian, retains the full factor $1/(1+\Delta\dot p/\dot p)$ in the perturbed on-track forcing and solves the perturbed time equation at the observation epochs. The homogeneous flow remains the Kerr first variation. Displaced-source gradients and the full perturbed-orbit Hessian are outside this model.

## How the proof is organized

1. Remove the weighted constant of each harmonic. Let $\Omega$ be the centered clock phase shape and $D_c=\beta\Omega+LH$, with unit $H$ orthogonal to $\Omega$ in the power metric. After subtracting $D/2$, profile the coefficients over half-ranges $50+|\beta|/2<50.261$ and $L/2<5.166$. There are 1,025 by 9 evenly spaced trial points. Relative nuisance parameters occupy the doubled rectangle. This basis change acts inside the complex exponential.

2. Each of 400 center panels has width .25 M. Write $d\nu=d\mu/.10$, $z=\int e^{i(t-c)/2}d\nu=\sigma(x+iy)$ and $m=\sigma\int d\nu$ at panel midpoint $c$. Put $u=.625/2$ and $b=\cos u$. The extra signed coordinate satisfies
$$
 |m-2x/(1+b)|\le(1-b)/(1+b),\qquad
 |m-x/b|\le (\sin u/b^2)(\sin u-|y|).
$$
The first follows by taking the extreme values of $1-2\cos v/(1+b)$ on $[-u,u]$. The second follows from $\cos v-b=(\sin^2u-\sin^2 v)/(\cos v+b)$ and total variation. The signed mass is allowed to vanish. The degree-15 Bernstein polynomials use 16 neighboring lag nodes at spacing .25. The first unswept impulse is fitted in $1,\cos v,\sin v$, remaining orders in $\cos(jv),\sin(jv)$. The residual is bounded using every Bernstein coefficient. Integrated powers are obtained from $z^j$, without dividing by signed mass.

3. The corrected phase center is $C_0|z|^2+C_1\Re z^2+C_2\Im z^2$. The supplied pointwise majorants are tabulated for $|z|\le .3,.5,1$. For each component, let $B(C)=|C_0|+\sqrt{C_1^2+C_2^2}$, and let $P$ be one of the three transfer matrices. The common radius at cap $r$ is at least the maximum of
$$
 E_{\rm ref},\quad r^2 B(C_{\rm ref}),\quad
 |P|E_{\rm alt}+r^2 B(PC_{\rm alt}-C_{\rm ref}).
$$
This includes a zero correction and both on-track corrections. The first-order response error under all transfers is below .187, including propagation, interpolation and omitted orders. See compare.py for the transfer check. The calculation is conditional on the archived force and correction envelopes.

4. Each remaining box has one complex unit contrast in each harmonic, orthogonal to its reference amplitude vector. A fixed orthogonal contrast pads unused harmonics. A real projection of a phase arc with center $\theta$ and radius $r$ onto a complex direction $f$ is bounded below by $|f|\cos(\min(\pi,|\operatorname{wrap}(\theta-\arg f)|+r))$. A free constant phase leaves its projected modulus unchanged. Summing squares of the eight nonnegative harmonic lower bounds gives an alternative squared separation. The compressed replay tests a raw minimum above 12.848 and a nominal leakage below .0001. A numerical budget .001 includes the measured compression penalty (<.0004) and floating-point safeguards.

5. Report [.95,1.05] if there exists a trial point where all score norms are below 8.18, and [9/11,11/9] otherwise. For Kerr the nearest point has residual norm ≤.920 from the clock and carrier directions, yielding total score mean norm below 1. For every exterior alternative each trial has at least one witnessing score with mean norm above $ .95(12.848-.187-.031-.18-.001)>11.82$. The norm squared is noncentral chi-square with 16 degrees of freedom and noncentrality equal to the squared mean norm. An error outside the target uses a union bound over **9,225 trial points**. A failure under Kerr uses only the nearest point and a union bound over **at most 100,000 scores**. Correlation between scores is allowed. The resulting outside error is ≤.049823 and the uniform Kerr success is ≥.98510. A separate procedure at threshold 8.05 tolerates an additional .14 units of mean error per model after scaling with uniform success ≥.95296.

## Evidence and limits

The data directory contains the exact finite phase, weight and clock arrays, a losslessly coded accepted partition, low-rank integer-coded lag and correction tables, source budget summaries and original full-replay diagnostics. The error charged for compression is measured against the original uncompressed tables. For lag coefficients this uses the sum of their maximal weighted column errors multiplied by the induced Bernstein one-norm. For the three quadratic and three radius tables it sums maximal weighted row errors. A negative radius reconstructed from tiny roundoff is clipped upward to zero.

The code verifies the finite-dimensional statistical certificate conditional on the supplied inputs. It does not recompute the Kerr scattering amplitudes, orbit, nonlinear envelope derivation or direct-wave bound from physical source files. The 49 M indistinguishability example is a different calculation. No population prediction or guarantee on a continuous observed waveform follows. Numerical safeguards use floating-point computations with explicit margins, without directed rounding. For the small lower tail in joint.wl, evaluate the CDF internally at 80 digits before displaying 25. The very small lower tail is sensitive to insufficient working precision. The independent Decimal sum in check.py avoids this problem.
