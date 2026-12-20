# Single-frequency cancellation

Run **python -B check.py** with Python's standard library and enabled assertions. **sharp.wl** checks algebraic identities in Wolfram Language and computes higher-precision roots. Its branch has 0 < b < a, 0 < bw ≤ π/2 and aw ≤ π.

The Fourier convention is exp(i p t). For a real signed measure of total variation at most V with F(b)=0, the extremal multiplier on this branch is E=(cos(bw)-cos(aw))/(1+cos(bw)). The three weights at −w, 0, w are V times (−1/2, cos(bw), −1/2)/(1+cos(bw)). The code checks the static amplitude and cancellation and samples the analytic dual residual. The continuum argument uses monotonicity of the sine ratios and is in the paper.

For V=0.1, a=1/2 and 5% tolerance, the all-phase and opposite-sign boundaries occur at E=10/41 and E=10/39, respectively. For b=11/30 they give half-widths 2.89 and 2.96 in mass units. Opposite-sign exclusion also requires an allowed central delay for phase alignment. This one-line result supplies no multiharmonic confidence guarantee.
