# Local overlap and the eleven-line receiver

All bounds below refer to a specific finite receiver for the redshifted 1.4-solar-mass secondary, $q=3\times10^{-5}$, distance 1 Gpc, and a hypothetical BBO low edge of .05 Hz. Use the pre-tabulated sky and source-inclination RMS powers, one-sided per-polarization PSD and independent standard real Gaussian noise in time. These are prescribed scalar means. No individual sky orientation or physical channel time series is reconstructed from the RMS power.

## Geometry and decision-independent selection

Keep prograde quadrupolar and octupolar azimuths $m=2,3$, no polar sideband ($k=0$), nonnegative radial index $n$ and $n+m\le7$. The count is 6+5. In the weak-field limit the two orbital frequencies approach one another, so $n+m$ orders these two families by the same approximate harmonic frequency. The criterion includes early radial harmonics instead of selecting only nearly circular components. Several geometric families were screened using noiseless design inputs. No observation was used to pick a line or taper.

At epoch i start with all such targets having nominal whitened amplitude $a_{ij}=\sqrt{W_{ij}}\ge12$. Their number is at most ten in any one cell. Retain every other nonzero-power line from the fixed archive as a possible contaminant. The reference and denser grids contain respectively 2,051 and 2,120 labels. The linear clock and five intrinsic phase corrections, the measured other-grid phase and the mixed-response phases apply as row offsets. The phase evolution within the cell is prescribed by the **reference Kerr** cubic Hermite polynomial matched to accumulated phases and their derivatives. Amplitudes, whitening, offsets, gains and masks are frozen at each cell's nominal receiver time. Distinct cells have independent noise.

## From a real record to independent complex samples

Write $D_j(t)=\sqrt{2/T}\,(\cos\phi_j(t),\sin\phi_j(t))$ over a live cell of duration T. Each line has a real two-vector of length $G a_j$, with one common gain G. The amplitude includes the exposure weight $T$ under the square root and the factor $1/S_{\rm eff}$ in power. Use a scalar taper $w=1$ over the central .68 T and $w=3x^2-2x^3$ on each .16 T shoulder, with x rising from zero at the outer edge to one at the inner edge.

Let $U=\int wD_{\cal M}^{T}D_{\rm all}\,dt$ with all selected targets first. To decide which extra lines enter ${\cal M}$, rank non-targets by $a_j\|\int wD_{\rm target}^T D_j\,dt\|_2$, and take K of them. The remaining columns stay in U for an adverse leakage calculation. The two designs use $K=32,14$. They fit at most 42 and 24 simultaneous real sine/cosine pairs, respectively.

Let $\widehat U$ denote the computed cross Gram. Symmetrize its modeled block to $\widehat H$. For the selector S of the first target quadratures form

$$
 B=S(\widehat H+\operatorname{diag}\lambda)^{-1},\qquad
 \lambda_j=
 \begin{cases}
 10^{-12} & \text{target},\\
 \max(10^{-10},.005^2/a_j^2)& \text{neighbor}.
 \end{cases}
$$

Both real entries of a line have the same penalty. The inverse only chooses filters. Every residual, including any target self-response mismatch, is charged below. The prescribed coordinate error allowance is $\epsilon=10^{-9}$ per real cross-Gram entry. For $m=|\mathcal M|$, $0\le w^2\le w$ implies
$$
 \operatorname{Cov}\left(B\int wD_{\mathcal M}^T\,dN\right)
 \preceq Q=B(\widehat H+2m\epsilon I)B^T .
$$
For target h put $g_h=(1-10^{-7})/\sqrt{\max(1,\sum_j\|Q_{hj}\|_2)}$ using two-by-two blocks. With $\Gamma=\operatorname{diag}_h(g_h I_2)$, $F=\Gamma B$, the actual covariance is at most I. This follows from $2xy\le x^2+y^2$ applied to the block quadratic form. If independent standard coordinates are required, add independent Gaussian noise of covariance I minus the true output covariance. This operation requires the calibrated covariance. The analysis is an existence argument for the specified finite statistic. The covariance is not assumed diagonal before completion.

Let $P$ select the target coefficients from the full signal, and form $R=F\widehat U-\Gamma P$. The per-target residual amplitude at unit source gain is bounded by
$$
 L_h=\sum_j a_j\left(\|R_{hj}\|_2+
   2\sqrt m\,\epsilon\,\|F_h\|_F\right).
$$
The second term uses the Frobenius bound on a $2m$-by-2 block of errors. This is uniform in all unmodeled row phases. It includes every archived line, independent of whether a neighbor was fitted or not. Keep a target row if $g_h a_h\ge12$ and $L_h\le .05$ for K32, or $L_h\le1$ for K14. The effective power is $g_h^2W_h$. These effective powers and the L arrays pass directly to the [tapered statistical test](../joint/taper.py). The K14 method uses its separate robust score direction. The global additional mean-error ball there must include any direct radiation. The purely rectangular, conditioned Gram calculation by itself does not control the sum of omitted carriers.

## Quadrature and numerical checks

Each Gram entry is a signed sum of two normalized integrals with phase $\phi_j\pm\phi_k$. This retains the sum-frequency channel, including a line's own double-frequency term. Divide the cubic Hermite half cells also at taper joins. On each further subdivision use local coordinate $x\in[-1,1]$ and write the phase as $a+b x+c x^2+d x^3$, with $|c|+|d|\le .25$.

For $|b|\ge28$, expand only the quadratic and cubic parts through order 8 and integrate their polynomial multiplied by the cubic taper against the linear exponential. The highest moment is 27. With $I_k=\tfrac12\int_{-1}^1 x^k e^{ibx}dx$,
$$
 I_k=\frac{e^{ib}-(-1)^k e^{-ib}}{2ib}-\frac{k}{ib}I_{k-1}.
$$
The recurrence multiplier is at most $27/28$. The real-axis remainder is $.25^9/9!$. At smaller frequencies use direct 70-point Gauss–Legendre quadrature. A linear-exponential Taylor series of degree 112 times the degree-24 nonlinear polynomial and the cubic taper has degree at most 139. The resulting error per real Gram entry is at most $4[.25^9/9!+e^{.25}28^{113}/113!]<4.21\times10^{-11}$ in real arithmetic. The remaining margin to $10^{-9}$ is a floating-point safeguard, without directed rounding. Doubling the subdivisions on test cells and independent time-domain Gauss integration of the actual real products provide additional numerical diagnostics. The latter uses 42 nodes, Hermite derivative control points and cells where the largest phase change of a product from its midpoint is at most 3.5. Its real arithmetic bound is $4(3.5)^{27}/27!<1.8\times10^{-13}$.

## Extra high-m calibration check

The receiver and selected harmonics remain fixed. The separate reference-grid file high_m.npz carries the extra $m=9,\ldots,18$ harmonic powers on the same 38 knots, derived from the highest retained outgoing-flux resolution using $8F_I/\omega^2$. It contains 17,550 additional labels. The m=8 overlap agrees exactly on shared input entries. Pass all extra amplitudes above $10^{-8}$ per cell through the same filters; for smaller entries, add $\sqrt2\sum_j a_j$ using the contraction above. This is a worst-phase upper bound, not a random-phase sum. The K32 and K14 added output norms are below .02008 and .01845. Reserve .021 from the global error budget for this check; do not add it a second time. The reference high-m input does not license a claim for uncomputed higher modes, source amplitudes, or a dense-grid high-m orbit.

## Physical scope

A row gain and an arbitrary constant angle per cell do not cover phase curvature changes inside a cell, intra-cell antenna or polarization evolution, nonlocal colored whitening, true frequency-edge leakage, or all higher source modes. Power averaging and the instantaneous cell-center gates define this stress experiment. The comparison does not give a uniform statement about the whole continuum of allowed boundary kernels or detector event rates.
