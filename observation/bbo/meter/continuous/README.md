# Smooth signed strength in the seven-line channel

This directory contains a continuous sampler and a numerical replay of the uniform approximation bound for $-1\le\gamma\le1$, $0\le\lambda\le1$. The fixed kernel has delay center $200M$, width parameter $49M$, and 47 real taps smoothed by six width-one boxes. The template is the odd midpoint from the calibrated two-sign calculation. It agrees bit-for-bit with the receiver template used to make this calculation.

## Run the replay

Use Python 3.10 or later with NumPy. No network, external files, SciPy, Wolfram installation or compiled extension beyond NumPy is needed.

~~~text
python -B replay.py
python -B sampler.py
~~~

The first command checks SHA-256 digests, the static ratios, polynomial identities, all 24 bound rows, direct multipliers and 13 independently registered phase samples per row. The second prints an example. Run without Python optimization so assertions are enabled. See [PROOF.md](PROOF.md) for the continuous enclosure, the compression bound and what remains conditional on supplied input arrays. The optional [identities.wl](identities.wl) records exact symbolic checks.

## Use the sampler

~~~python
from sampler import Family
import numpy as np

r = Family(job='reference', view='rms', model='ideal', minamp=12.)
phase, allowance = r.phase(gamma=.61, sweep=.4)
signal = r.mean(.61, .4, gain=.98, clock=17., intergrid=.6,
                intrinsic=[5., 3., -1., -7., 2.], phases=np.arange(7.))
data = r.draw(.61, .4, seed=42, count=32)
print(r.n, r.static(.61), phase.shape, allowance.max(), data.shape)
~~~

The draw example uses the default nuisance values. Pass the same keywords as mean to draw when simulating a particular nuisance configuration. For a stored direct registration use, for example, r.phase(.36, .73, registered=True). All available stored points are in r.data['pairs'].

* job is reference or dense. The two are separate quadrature checks. view is rms or fixed. The former uses inclination-averaged powers. The fixed line of sight has cosine $-.32115665078163147$.
* model is ideal for the resolved-line array, seven for conservative real Gram weights, or excise for projected weights with the poorly conditioned 13 cells removed. minamp is a deterministic cut on the nominal effective amplitude, applied after the chosen Gram weight. Set zero for all positive weights. With 12, the RMS ideal and excised models have 854 and 776 complex coordinates.
* Rows follow ascending epoch and harmonic index, identical to NumPy boolean selection from the original $501\times8$ carrier table. The first column $003$ never crosses .2 Hz. Surviving harmonic order is $103,004,104,005,105,006,106$, with the middle integer zero. Each free phase is constant across its line. clock is in detector mass units. intergrid multiplies the precomputed Hermite-aligned carrier difference. The five intrinsic inputs are in units of $10^{-6}$ in $e,\cos\iota,\chi,\log M$ at fixed $q$, and $\log q$ at fixed $M$, respectively.
* Returned complex coordinates are whitened after reference-phase removal. Each real and imaginary noise component has variance one. The mean uses the compressed orbital response, with the approximation radius separately supplied by phase. A supplied extra vector is added directly in these units. No particular escaping-wave phase is assigned or injected by default. Its possible effect is included in the norm certificate. The functions simulate the calibrated receiver and not an instrument time stream.
* Static values at spin .8 are $C(\gamma)=(1-|\gamma\zeta|^2)/|1+\gamma\zeta|^2$, with $\zeta$ recomputed from the specified box smoothing, real taps, horizon factor and tortoise-phase convention. In particular $C(+1)=.94741965279436$, $C(-1)=1.05549847636214$.

## Read the table

[Bound rows](bounds.csv) are **per unit of $|\gamma|$**. The phase_poly column refers to the actual fixed template. phase_exact also allows replacing its two nominal endpoint phases by the exact registered values in the retained model. total_smooth adds the actual smooth direct-radiation cap and .001 numerical reserve. total_broad substitutes the more conservative total-variation cap. Multiply by gain and $|\gamma|$ for the complex mean error in the calibrated measurement. The projected error column concerns the scalar phase contrast only.

| BBO | Complex coordinates | Phase with reference allowance | Including smooth direct | Including unrestricted direct |
| --- | ---: | ---: | ---: | ---: |
| RMS all positive | 902 | .130234 | .131684 | .147676 |
| RMS minimum amplitude 12 | 854 | .129449 | .130899 | .146891 |
| RMS excised all positive | 824 | .126382 | .127832 | .143824 |
| RMS excised minimum amplitude 12 | 776 | .125582 | .127032 | .143024 |
| Fixed view all positive | 902 | .154288 | .155761 | .170834 |
| Fixed view minimum amplitude 12 | 871 | .153786 | .155260 | .170332 |
| Fixed view excised all positive | 824 | .149878 | .151351 | .166424 |
| Fixed view excised minimum amplitude 12 | 792 | .149335 | .150809 | .165881 |

The table rounds up across both grids. The source masses are $1.4$ and $46666.6667\,M_\odot$, $q=3\times10^{-5}$, redshift .203635740014 at a luminosity distance of 1 Gpc. The detector curve is the prescribed one-sided Yagi–Seto v2 BBO effective PSD $(5/8)(2\,10^{-49}f^2+4.58\,10^{-49}+1.26\,10^{-51}f^{-4})$ in Hz units, with the [.2,10] Hz center-frequency gate and archived resonance mask. The supplied weights already contain the time exposure, angular normalization and PSD.

The calculation starts with the supplied arrays. It does not recalculate the upstream Kerr orbit, mode scattering, impulse moment quadratures or per-cell Gram matrices. The independent registration samples solve the reciprocal and implicit time section using the retained degree-seven flight polynomial. The Taylor and geometric bounds charge the missing higher terms separately. Numerical checks do not replace directed-rounding interval arithmetic.
