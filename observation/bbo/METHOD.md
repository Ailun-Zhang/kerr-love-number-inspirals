# What is being checked

## Observation and sign conventions

The source-frame example has $M=46666.6667\,M_\odot$, $\mu=1.4\,M_\odot$, $q=\mu/M=3\times10^{-5}$, spin .8 and luminosity distance 1 Gpc. The illustrative flat cosmology has $H_0=70$ km/s/Mpc and $\Omega_m=.3$, giving $z=.203635740014$. Detector-frame times use $(1+z)M$, about .27666 seconds per primary mass unit. The sampled segment spans 82.064 days. There are 501 epochs, with 481 live in the original mask. The two grids, reference and dense, are separate checks of the numerical setup. No data or probabilities are pooled across them.

Use $G_{\rm Newton}=c=1$ and dimensionless primary-mass units. A mode label $J=(n,k,m)$ gives $\omega=J\cdot\boldsymbol\Omega$. Physical carrier frequency is $|\omega|/(2\pi M_z)$. The harmonic convention is $e^{im\varphi-i\omega t}$. An outgoing return at lag s has transform $e^{ips}$ with $p=\omega-m\Omega_H$. The stored receiver quadratures are rotated to the positive real reference. Their phase differences enter as $e^{+i\delta}$. Each complex row has independent unit-variance real and imaginary Gaussian noise. For row i the unperturbed modulus is $A a_i$, $a_i=\sqrt{W_i}$, with $A\ge.95$ in the positive tests.

The effective BBO design spectrum in Hz is
$$
 S_{\rm eff}(f)=\frac58(2\times10^{-49}f^2+4.58\times10^{-49}+1.26\times10^{-51}f^{-4}).
$$
This uses eight equivalent orthogonal interferometers and a single-polarization average power response of 1/5. The sky-averaged spectrum and source inclination RMS are two separate power averages. The gate uses the frequency at the cell center, with upper edge 10 Hz. Use of .05 Hz assumes optimistic foreground access. The compact exposure reconstruction and [real receiver calculation](overlap/receiver_notes.md) use the same timestamp and power arrays. None of these claims uses actual mission data.

## Two profiles with the same static amplitude

For a fixed dimensionless real signed response $\mu_c$, each tap is smoothed by a sixfold convolution of unit-area boxes of width one. At spin .8 set
$$
 p_0=-1/2,\quad\kappa=3/16,\quad
 \zeta_c=e^{-i(1.6+2\ln .6)}
 \prod_{j=1,2}\frac{p_0+ij\kappa}{p_0-ij\kappa}
 \bigg[\frac{\sin(p_0/2)}{p_0/2}\bigg]^6\sum_l q_l e^{ip_0 t_l}.
$$
The two supports are $[151,249]$ and $[189,287]$ in primary mass units. Both have half-width 49. The signed mixture $\alpha\mu_{200}+\beta\mu_{238}$, $|\alpha|+|\beta|\le1$, may occupy their full union, whose half-width is 68. It is a specified two-dimensional family. The coefficient norm bound on the mixture's total variation is below .09992. Both basis profiles have $\zeta\simeq.027000008514-8.06468\times10^{-9}i$, equal to within $10^{-13}$. The exact computed static target is
$$
 C=\frac{1-|\alpha\zeta_{200}+\beta\zeta_{238}|^2}
         {|1+\alpha\zeta_{200}+\beta\zeta_{238}|^2}.
$$
At equal amplitudes the nominal reader uses $t=\alpha+\beta$ and $C(t)=\Re[(1-t\zeta)/(1+t\zeta)]$. Positive unit strength gives .94741965, negative gives 1.05549848. The interval endpoints reverse under this decreasing map. Each static endpoint is padded outward by .00063, including the spin allowance at $|\Delta\chi|\le10^{-5}$ and the negligible profile mismatch. [limits.wl](limits.wl) checks a conservative static change smaller than .000559.

The calibrated orbital phase uses fixed-geodesic loss inputs, a prescribed reciprocal rate correction and an implicit change to the common observation-time section. The homogeneous orbit propagation retains the Kerr first variation. For the jth cavity return the chirp factor is $\exp(ip\tau-i\lambda\dot\omega\tau^2/2)$ with $\tau$ the total of j delays. $\lambda\in[0,1]$ is common. The two endpoint phase tables called angle or response use the first-order orbital model. The tables called corrected add the specified rate and time-section correction. The [continuous one-profile derivation](meter/continuous/PROOF.md) and [signed two-profile derivation](joint/PROOF.md) describe the moment and truncation controls.

## The two measurements

- **Seven lines, 0.20 Hz.** The nominated family has $\mu=\gamma\mu_{200}$, $-1\le\gamma\le1$. Among the eight $n=0,1$, $k=0$, $m=3,4,5,6$ labels, 003 never reaches the gate. The seven retained labels are 103, 004, 104, 005, 105, 006 and 106. The fixed template is the odd half-difference between the signs at $\lambda=.5$. The scalar mean allowance $b=1$ includes continuous orbital residuals and direct radiation, after harmonic constants are absorbed. See the two-grid [continuous bounds](meter/continuous/bounds.csv). The .15-radius and alternative-view entries in [the sensitivity table](tables/risk.csv) describe abstract error allowances. They require checking the full physical error budget before use.
- **Eleven lines, 0.05 Hz.** The two fixed templates are the averages over the two sweep endpoints of the odd half-differences. Labels have $k=0,\ m=2,3,\ n\ge0,\ n+m\le7$. The weighted contrast is orthogonal to their difference. Its response to either template is the same positive number d. The directional bias from the mixed orbital approximation is charged separately because its full-vector residual need not be small. The independent-line error ball contains the direct wave. The tapered versions additionally charge the row leakage vector L. A calibrated, independent complex noise pair is obtained in the finite real receiver after covariance completion. The 14-neighbor version uses a leakage-aware contrast chosen before the observations.

Each line has a free constant phase. There is a common $\pm50M$ clock phase, a continuous coefficient in $[0,1]$ on the measured other-grid phase difference, and five phase-derivative labels $e_f,\cos\iota_f,\chi,\ln M,\ln q$ with independent half-widths $10^{-5}$. The sampler accepts those offsets in units of $10^{-6}$. The nominal timing, exposure and emission inputs stay fixed. Changes to the actual source and its full feedback as these labels vary would need additional control.

## Intervals and probability bounds

Use the amplitude gate $a_i\ge12$ on the calibrated powers before seeing noise. Subtract half of the other-grid discrepancy and unwrap the phases within each harmonic in time order. A deterministic bound on every consecutive retained pair, including across gaps, must be strictly smaller than $\pi$. Each chain then has an unknown constant multiple of $2\pi$, absorbed by its constant phase column. Some PSD stress cases fail this sufficient condition, as shown in [the explicit failure log](tables/no_lift.txt). A missing lift certificate is inconclusive.

A real unit contrast $u$ applied to amplitude-weighted lifted phases gives a score centered at $d t$ up to bounded errors. It removes the weighted nuisance columns. Use $t=\gamma$ for seven lines. For eleven lines $t=\alpha+\beta$. Each hypothesis can select a deterministic complex perturbation with whitened norm at most $A b$, independently of the other hypotheses. A row leakage cap $A L_i$ is additional. The nominal global radius is $b=1$.

Define $\theta_i=\arcsin[h/(.95(a_i-b-L_i))]$, where $h=5.50$ or $5.55$ for the seven- or eleven-line case, respectively. The probability of any angular noise leaving its cone is at most $p_{\rm bad}=2N\Phi(-h)$, for N retained complex rows. Conditional on staying in the cones, noise angles are independent, symmetric and decreasing in absolute angle. The cone tail at half-angle x is bounded by $2\Phi(-|\mathrm{mean}|\sin x)$. Conditioning reduces absolute tails. Monotonicity of $\sin x/x$ gives a centered Gaussian comparator with deviation $\theta_i/h$. Convolution with another symmetric decreasing density preserves central probability order, so replacing coordinates one by one gives the Gaussian comparator with
$$
 \sigma=\left\|u_i a_i\theta_i/h\right\|_2.
$$
Let B include the deterministic angular bias and the applicable orbital score reserve. The radius of the signed-strength interval is $(B+1.97\sigma)/d$. Clip the point estimate and signed endpoints to $[-1,1]$, transform the endpoints in reverse order and add the static padding. The analytic bounds used in the kit are
$$
 \mathrm{coverage}\ge1-p_{\rm bad}-2\Phi(-1.97),\qquad
 P_{\mathrm K}(\mathcal I\subseteq[.95,1.05])
 \ge 1-p_{\rm bad}-2\Phi\!\left(-\frac{.89d-2B-1.97\sigma}{\sigma}\right).
$$
A negative probability lower bound is reported as zero. At either full-strength endpoint the corresponding one-sided exclusion bound for $C=1$ replaces .89 by .988 and the last factor 2 by 1. These constants include the spin padding. See [the actual decision tables](tables/taper_reader.csv) and [the optional Wolfram comparison](tables/wolfram_limits.txt).

## Why three upper or ambiguity checks have different meanings

1. **Seven-line ambiguity.** For positive $c=238$ at zero sweep, the attainable displacement in the seven-line RMS selection is below .749, using three linked angular offsets and a clock within the allowance. Add .018 for the direct contribution and reserve. This is inside an allowed Kerr perturbation ball of radius one at unit gain. An expanded family valid for both would have an indistinguishable pair of distributions at this point. The one-profile success guarantee cannot be transferred to the other shape. The extra profile is deliberately outside the seven-line calibration.
2. **Full reference arrays at .20 Hz.** Use the two signs of the $238M$ alternative at zero sweep, the fixed feasible offsets in [full_alternative.py](full_alternative.py), and all archived labels. Relative to Kerr, let the two centers be $e\pm s$, with Euclidean lengths at most .066 and 1.519. Both static values are outside the target. Coverage limits a narrow report to .05 under either true alternative. At the centers the probability is at most $\alpha'=\Phi(\Phi^{-1}(.05)+.017)$ after allowing the specified shift. Relative to the centered distribution at e, the equal mixture has likelihood ratio proportional to $\cosh(s\cdot(Y-e))$. Thus its least-likely central strip maximizes centered probability at fixed mixture probability. Solve $\Phi(v-\|s\|)-\Phi(-v-\|s\|)=\alpha'$. A second normal shift gives the upper bound $\Phi(\Phi^{-1}(2\Phi(v)-1)+\|e\|)$, below .179. The **reference-only** high-m sensitivity check adds .570 and .031 in quadrature to 1.519 and .066. It keeps the .017 radius and gives less than .210. These extra emitted lines use the original orbital forcing and direct-return readback. No new high-m driving or direct waves are introduced. This full-array comparator gives a probability limit and does not claim equality of the full means.
3. **Sideband deletion at .05 Hz.** The six labels $n\le2$ retain 96.14% of the power of the selected ideal eleven. The mixed witness $(\alpha,\beta)=(-.04,-.89)$ has $C=1.05151352$. It remains outside after the static pad. With fixed shifts its six-line distance is below 4.63034 at unit gain. Choose opposite .95-unit displacement vectors along the difference, each before the common .95 gain. The direct contribution is below .028 and the orbital allowance below .005. The resulting separation is at most $.95(4.63034-1.9+.028+.005)=2.625173$. A Gaussian shift bounds worst-case success by $\Phi(\Phi^{-1}(.05)+2.625173)<.837$. This requires independent admissible mean errors under the two hypotheses. A shared offset cannot give the same construction.

The finite arrays, receptor definitions and model allowances specify the domain of these calculations. There is no bound here on general unknown reflectors, intra-cell waveform errors, actual confusion subtraction, all higher modes, post-adiabatic dynamics, a fully displaced background or event rates. All checks use real-arithmetic inequalities and floating-point safeguards without directed rounding.
