# Verification boundary and numerical method

## Observation

The fixed source has detector-frame masses $10^6+30\,M_\odot$, spin .80, distance 1 Gpc, terminal inclination 15 degrees and eccentricity .07. The early eccentricity is .472064. The four-year arc ends at 1.3 times the separatrix semilatus rectum. The source, polarization, LISA epoch and spin-view angles are stored as a five-element view vector in the direct tables. The Taiji-p orbit leads LISA by 40 degrees, both at positive 60-degree inclination. TianQin has a geocentric 3.65-day rotation and a three-month observing season per half year. These are idealized mission assumptions.

Each retained complex noise quadrature has unit real variance. The model resolves different frequency triplets $J=(n,k,m)$ and combines angular multipoles coherently at fixed $J$. The reference data have 2,051 lines and the denser data have 2,120. There are 501 epochs, including common zero-weight masks near low-order resonances. The positive statistic keeps the eight strongest harmonics. It does not assume phase unwrapping. Clock shifts act through the frequency-linear phase at fixed epochs.

This is a reduced certificate. The calculation begins with the **tabulated response of the orbital phases, mode powers, absolute source envelopes and orbit-variation operators**. It does not reconstruct the Kerr radial solutions, the full directional emission amplitudes, the original instrument engineering model or the nonlinear compact-object interior. Errors attributed to the upstream orbit and angular-mode calculation are accepted inputs where identified below. The finite-dimensional enclosures use explicit analytic remainders and numerical guards. They are not directed-rounding proofs of all floating-point operations.

## FREE and MASS

Let $d\nu=d\mu/.10$, with total variation at most one. For a center-bin midpoint $c$, write $z=\int e^{i(t-c)/2}\,d\nu(t)$. At spin .8, $p_0=-1/2$, $\kappa=3/16$, $2\varphi=1.6+2\ln(.6)$ and $H(p)=\prod_{j=1}^2(p+ij\kappa)/(p-ij\kappa)$. The static observable is
$$
 \zeta=.1e^{-2i\varphi}H(p_0)e^{-ic/2}\bar z,\qquad
 {\cal C}=(1-|\zeta|^2)/|1+\zeta|^2.
$$
The interpretation as a sum of two cubic logarithms requires the same exterior, diagonal linear matching and the stated nonlinear source completion. This is indirect inference from the linear response.

For a $j$-fold product of delays, $u$ denotes their mean minus $c$. Replace each response coefficient by $A\cos(ju/2)+B\sin(ju/2)$ with a bounded residual. Integration of the fitted part against the product signed measure gives exactly $A\Re z^j+B\Im z^j$. All coefficients are fitted and then enclosed throughout the lag cells with degree-15 Bernstein polynomials. The residual is evaluated on the whole cell and the phase power error is charged using the total-variation bound. The retained sweep terms come from the phase $p\tau-\lambda\dot\omega\tau^2/2$ with cumulative delay $\tau$ and $0\le\lambda\le1$. The source and barrier maps in this sweep diagnostic are instantaneous.

The bank has lag spacing .25, begins at 142, and retains coefficients through return order nine and sweep degree five subject to the envelope cutoff. The per-row error ledger includes discarded small terms, Taylor, interpolation and geometric tails. [compact.py](compact.py) reconstructs the three fundamental phases and the sinusoidal fit. The unweighted phase tables were stored using a truncated SVD and integer-quantized coefficients. The maximum residual over lag nodes was measured against the original arrays in the weighted signal norm before export. The sum over retained terms times the maximum absolute column sum of the Bernstein transform is below $5\times10^{-8}$ whitened units. That export comparison is supplied, and its budget is charged in the score replay. The original uncompressed grids are not duplicated.

[cover.py](cover.py) reconstructs the dyadic parameter partition from the accepted leaf records. Any absent leaf must be independently proved safe from the static formula. This verifies the lag range, both signs, static exclusions, and coverage of the continuous relative-clock, phasor, sweep and mass coordinates. [scores.py](scores.py) reconstructs the complex contrasts from the accepted boxes. For each harmonic it subtracts a weighted constant, so that an arbitrary initial phase merely rotates the complex output. The support is bounded by the minimum projection over every allowed phase arc. A branch may stop as soon as its accumulated squared lower bounds suffice. Pad each unused harmonic by a fixed unit contrast perpendicular to the reference amplitude. Thus there are still sixteen real noise components. The small numerical orthogonality errors are included in the reported guard.

FREE covers half-width .5 with no intrinsic mass shift. The reference and dense runs use 90,115 and 92,222 filters. The guaranteed separation is 12. MASS covers .25 with $M'=M/s,\ q'=q/s,\ \mu'=\mu/s^2,\ |s-1|\le5\times10^{-6}$. Here $q=\mu_{\rm secondary}/M$. The reference and dense runs use 381,835 and 389,519 filters. Both reach separation 18. The adiabatic time map $M/q$ is unchanged and the accumulated phase is multiplied by $s$ exactly. Every response coefficient of sweep order $a$ acquires $s^{1-a}$; the arc radii cover the full multiplier range. The two sets of positive scores total 953,691.

A narrow report requires at least one candidate null template at which **all** scores are below the chosen threshold $r$. For any fixed alternative with ${\cal C}$ outside the target, one score per template suffices. Its error bound is $m F_{16,\nu_A^2}(r^2)$, where $m$ is the number of null templates and $F$ is the noncentral chi-square CDF. Under Kerr only the nearest template is needed, giving success at least $1-N[1-F_{16,\nu_K^2}(r^2)]$ with $N$ the number of scores. These union bounds do not require independence between scores. FREE uses $m=1025,\epsilon<.652$; mass and age use the rectangular clock and mass grids in [check.py](check.py). The alternative mean lower bound includes the response error budgets, while the Kerr mean upper bound includes the grid offset. Both include any extra deterministic errors. The result is an existence bound rather than a timing forecast for a practical parameter search.

## AGE, transfer and direct radiation

[orbit.py](orbit.py) rebuilds the adiabatic interpolation, time relabeling and dense-output derivative bound. AGE uses the same MASS filter boxes with the inclusion proof
$$
 |s-1|\le4.5\,10^{-6},\quad |h|\le5\,10^{-7},\qquad
 M'=\frac{M}{s(1+h)},\quad q'=\frac q s .
$$
The true dimensionless age is multiplied by $1+h$. Project the first age derivative into the already covered mass and clock phase coordinates, and bound the residual. The script checks the inclusion and the residual norm, the second-order phase curvature, the variation of the entire absolute return envelope and changes to the calibrated scalar mode powers. These are two independent coordinates with correlated physical masses. Intrinsic spin, eccentricity and inclination are fixed. The shifted age calculation does not supply an unknown polarization-dependent emission phase.

[direct.py](direct.py) reconstructs the finite-arm A/E operator and the no-foreground PSD. For every archived outgoing frequency line it bounds the squared polarization change by
$$
 (4/\pi) U_J B_m [V/(1-R_{\max} V)]^2
$$
where $U_J=\sum_\ell |T_\ell V_{H,\ell}/\omega^2|^2$ is tabulated on the source knots. $B_m$ is the finite spin-weighted angular-basis power for the two viewing cosines. Multiplying by the largest A/E eigenvalue and the calibrated inverse noise gives a full-signal norm below .18 at $V=.10$. This bound uses 1,741 or 2,023 distinct outgoing lines and the finite angular basis of the source table. The direct and orbital line lists serve different roles.

## Smooth 49 M alternative

The two signed densities are $d\mu_\pm=\pm\sum_l q_l B_6(t-t_l)\,dt$, where $B_6$ is the sixth convolution of the unit box on $[-1/2,1/2]$. The 47 exact rounded taps are in [evidence.json](data/evidence.json), key static. The support is $[151,249]M$. The signed Fourier response is $\pm[\sin(p/2)/(p/2)]^6\sum q_l e^{ipt_l}$.

[witness.py](witness.py) independently convolves the signed tap polynomial, builds the $6j$-fold box density for every return, and integrates it against the reduced lag bank by splitting at all spline and interpolation knots. This checks consistency with the higher-order smooth response used by [smooth.py](smooth.py). The higher-order input retains fifteen returns and terms up to sweep degree seven; its forcing-level Taylor bounds are supplied from the upstream computation. The code reconstructs all periodic Gram matrices on twelve sweep cells using every retained observed harmonic, with and without foreground. It integrates the conditional Gaussian hinge using 65,536 cells and a cellwise upper sum. The simpler analytic upper check uses the two means $e\pm s$, a radius $\delta$ per mean including .18 for direct radiation, and
$$
 \Phi\left(\Phi^{-1}\left[\Phi(\Phi^{-1}(.05)+\delta)e^{\|s\|^2/2}\right]+\|e\|\right).
$$
The tighter numerical bound depends on the same model assumptions. The statement concerns the exchange combination at the reference source. Additional signal contributions beyond the declared deterministic budgets could alter it.

## Data map

The suffixes **reference** and **dense** identify the two orbit resolutions. The two grids constrain numerical sensitivity, not two source populations.

- modes files contain the orbital epoch coordinates, scaled times, fundamental phases and frequencies, integer harmonic triplets, all nominal and no-foreground weights, the eight retained harmonic indices and their per-mission powers, and smooth-return phase polynomials for both signs.
- lag JSON files specify the retained powers, source remainders and compression ledger. NPZ keys ending in left and right store the transposed left factor and integer coefficients. Divide the phases into 501 epochs and three fundamentals using the code in [compact.py](compact.py).
- free and mass NPZ files store exact box endpoints by coordinate lookup and the chosen harmonic count. The JSON files give the lag panels, upstream replay summaries and separation targets.
- age tables contain clock and shape slopes, the fundamental matrix, moment-to-action map, absolute source envelope, angular powers, response and exposure on the calibrated modes. [age_checks.csv](data/age_checks.csv) records independent integrations at all four physical corners on both grids.
- direct tables contain line triplets, angular intensity bounds, detector-frame unit vectors and the map from the original whitened coordinates. The original radial solutions and binary waveform archives are excluded.
