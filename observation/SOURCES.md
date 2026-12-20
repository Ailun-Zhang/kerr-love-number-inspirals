# Sources and verification boundary

## Attribution

**[Alan Zhang](https://orcid.org/0009-0000-1187-0755)**  
Department of Physics and Astronomy, McMaster University, Hamilton, Ontario L8S 4M1, Canada  
Perimeter Institute for Theoretical Physics, Waterloo, Ontario N2L 2Y5, Canada

The author directed the research and is responsible for the numerical models and interpretation. Codex assisted with calculations, code preparation and verification. The article gives the full acknowledgments. Please cite the accompanying research article and the version of this repository used in a calculation.

## Source model

The orbit and angular tables come from computed Kerr trajectories and mode sums. The calculation uses [pybhpt 1.1.1](https://doi.org/10.5281/zenodo.24181089), with the perturbative formalism described by [Nasipak](https://arxiv.org/abs/2507.07746), and geodesic comparisons using [KerrGeoPy](https://doi.org/10.21105/joss.06587). These tools enter the original source calculation. Using the stored arrays requires only the packages in [requirements.txt](requirements.txt).

The two orbit resolutions are the reference calculation with 384 panels and four quadrature nodes per panel and the dense calculation with 641 panels and six nodes per panel. Each uses 501 nominal observation epochs. The labels describe numerical resolution. Treat the two calculations separately. Keep only the designated exposure on each epoch.

The data files are model outputs. The [four-year response map](four_year/response/METHOD.md) describes the loss, interval and phase tables, including the integer-coded lag operators. The [decihertz map](bbo/DATA.md) identifies the inputs to the interval and overlap calculations. The data in a compressed NumPy file can be examined without extracting any source archive.

~~~python
import numpy as np
with np.load("bbo/joint/joint_reference.npz", allow_pickle=False) as table:
    print(table["J"])                 # rows in radial, polar, azimuthal order
    print(table["W"].shape)           # (501, 11)
    print(table["mask"].sum())        # 3598 retained complex rows
~~~

## Detector assumptions

The decihertz power spectral density uses the revised expressions of [Yagi and Seto](https://arxiv.org/abs/1101.3940v2), Eqs. (5) and (6), with the effective eight-channel factor $5/8$. See also [the BBO subtraction problem](https://doi.org/10.1103/PhysRevD.73.042001). The 0.05 Hz extension and additional foreground terms are assumptions varied in these calculations. No achieved sensitivity or detection rate is inferred.

The millihertz example uses the [LISA proposal](https://arxiv.org/abs/1702.00786), the [alternative LISA–Taiji network geometry](https://arxiv.org/abs/2105.00746) and the [TianQin orbit and response](https://arxiv.org/abs/1803.03368). The foreground prescriptions use [Robson, Cornish and Liu](https://doi.org/10.1088/1361-6382/ab1101) and [the Taiji confusion-noise model](https://doi.org/10.1103/PhysRevD.107.064021). The resolved inspiral and circular benchmark have different orientation and response conventions. For the former see [the direct-wave calculation](four_year/response/direct.py). For the latter see [the circular benchmark](controls/circular_torque/README.md).

The three effective millihertz noise curves in the circular benchmark were computed using the detector conventions in the author's [earlier numerical work](https://github.com/Ailun-Zhang/odd-order-overtone-resonances) accompanying [Odd-Order Nonlinear Overtone Resonances in Black Hole Ringdown](https://arxiv.org/abs/2612.07949v2). Its [MIT notice](notices/prior_detector_model.txt) is retained for that source. Third-party references remain subject to their respective terms. This directory grants no additional rights to third-party material.

## What is independently recomputed?

The programs reconstruct the chosen harmonic powers, likelihood bounds, phase-lift and angular guarantees, numerical response comparisons, and simulated readouts as specified by the relevant scripts. The full decihertz replay reconstructs the local real-carrier Gram matrices and compares independent time quadratures at selected crossings. The full four-year replay reconstructs the covering scores from the reduced inputs, checks all sweep cells for the smooth alternatives and reproduces the nuisance comparisons.

Some inputs are supplied as deterministic bounds. Examples include omitted returns, the registered observer-time remainder and the absolute all-line direct-radiation sum. Their numerical use can be checked here. The scripts do not regenerate the original angular scattering problem or solve a new self-force trajectory for each perturbed parameter. Intensive calculations use double precision with explicit model-dependent margins. The small probability tails use independent high-precision or analytic checks where identified. These margins are conditional on the stated model and are not a directed-rounding proof of the entire calculation.

The [digest list](SHA256SUMS.txt) covers every supplied file here except the list itself. It is used to detect accidental changes. The numerical programs do not download any inputs. The figures use reference tables from synthetic calculations, including 4,096 repeated noise samples per recovery scenario. Empirical frequencies in those tables illustrate the readers. The formal guarantees come from analytic bounds and deterministic controls.
