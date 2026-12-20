# Probing Cubic Love Numbers through Black Hole Absorption

[Alan Zhang](https://orcid.org/0009-0000-1187-0755) · [Preprint](https://doi.org/10.5281/zenodo.25456419) · [Citation](CITATION.cff) · [Source conventions](observation/SOURCES.md) · [Input checksums](CONTENTS.sha256)

What can a companion's orbit tell us about a nonlinear tide? In a Kerr exterior, exchanging a driving tide with the measured multipole can isolate a pair of logarithmic cubic responses. The sum of their imaginary parts, divided by its Kerr value, equals the stationary quadrupolar torque ratio. The calculation assumes the centered vacuum expansion and a diagonal linear response used in the paper.

There are two ways to explore the result here. The [stationary calculation](stationary/) reconstructs five complex linear responses from five cubic readings and predicts six others. The [observation experiments](observation/) test the accuracy of a torque prediction from the orbital phases of a simulated inspiral. They use synthetic signals, with no measured detector data.

![Eight harmonics of a four-year eccentric inspiral and the times at which the observations distinguish two inner responses from Kerr](figures/mission.png)

The top panel shows the eight strongest harmonics. In the lower panel each detector curve shows when it accumulates signal power in those lines. The other two curves show the separately normalized squared distances from Kerr for two returns with identical stationary torque, before fitting initial phases. The blue band and vertical line mark the central 80% and median of the short-return distance squared. The end of the record precedes plunge.

## Reproduce the analysis

Run the commands below in this directory using Python 3.12 with assertions enabled. Use a fresh environment for the pinned dependencies. After installation the calculations and plots run offline.

~~~sh
python -m pip install -r requirements.txt
python -B verify.py
~~~

This checks file integrity and runs the stationary inversion and the quick observation checks. To inspect the change in mode selection, repeat the comparison at equal signal-to-noise ratio or draw the full figure set, run

~~~sh
python -B observation/bbo/equal_power.py
python -B diagnostics/extra_lines.py
python -B diagnostics/resets.py
python -B plots/run.py
~~~

The last command writes nine vector PDFs to **build/figures**. The [archived figures](figures/) are provided for comparison. To reproduce the longer numerical checks and the extra cutoff curve, run

~~~sh
python -B observation/verify.py --full
python -B diagnostics/cutoff_table.py
~~~

Some checks take several minutes. The inputs are finite numerical tables. See the [observation guide](observation/README.md) for individual commands, data locations and the meaning of the two calibration grids.

## Results and figures

| Question | Where to look |
|---|---|
| How can two third-order measurements isolate a linear torque? | [Exchange of multipoles](figures/exchange.pdf) and [exact inversion](stationary/invert.py) |
| How can two returns exert the same torque and affect the orbit differently? | [Delays and frequencies](figures/memory.pdf) and [four-year track](figures/mission.pdf) |
| What does an unknown duration cost? | [Success bounds](figures/bounds.pdf) and [network calculation](observation/four_year/README.md) |
| What if a fitted profile is wrong? | [Injection and recovery](figures/recovery.pdf) and [noisy trials](observation/bbo/compare_readouts.py) |
| How much do the weak harmonics contribute? | [Timing and weights](figures/sidebands.pdf), [additional harmonics](diagnostics/extra_lines.py) and [time cuts](observation/bbo/README.md) |
| Can lower frequencies help even with additional noise? | [Bandwidth comparison](figures/sensitivity.pdf) and [equal-power calculation](observation/bbo/equal_power.py) |
| What if phases lose coherence at resonance crossings? | [Independent phases and additional orbital offsets](diagnostics/resets.py) with [numerical results](diagnostics/resets.json) |
| How well is the stationary map conditioned? | [Condition numbers](figures/conditioning.pdf) |
| Could a second frequency band help with a direct effect? | [Circular benchmark](figures/band.pdf) and [control calculations](observation/controls/) |

## Interpreting the numbers

* A success means that the entire interval lies within 5% of the Kerr value when Kerr is true. Every interval used in a bound must also cover the true value at least 95% of the time throughout its stated model family.
* At fixed total power in eleven harmonics, adding low-band noise while retaining the earliest frequencies gives a substantially stronger test than a higher cutoff in this example. Other harmonic sets can change the conclusion. The [extra-line check](diagnostics/extra_lines.py) varies the set without matching the power a second time.
* The full-frequency and time-cut examples have different denominators and different allowed uncertainties. The physical scope includes the adopted response families, orbital calibration and detector noise conventions. The calculations neither predict an event rate nor isolate an arbitrary finite cubic Love coefficient.

The optional [Wolfram Language checks](wolfram/) reproduce several analytical and probability steps. The [radial exchange calculation](stationary/exchange_map.wl) reads the same projected coefficients as the Python check. Numerical results may differ in the last digits across linear algebra libraries.

## Related papers

| Study | Preprint | Code |
|---|---|---|
| Cubic Love Numbers of Kerr-Newman Black Holes | [Zenodo](https://doi.org/10.5281/zenodo.25248655) | [GitHub](https://github.com/Ailun-Zhang/kerr-newman-love-numbers) |
| A Radiative Null Test for Cubic Love Numbers of Kerr Black Holes | [Zenodo](https://doi.org/10.5281/zenodo.25456386) | [GitHub](https://github.com/Ailun-Zhang/kerr-love-number-pulses) |

## License

The author’s code and its documentation are available under the [MIT license](LICENSE). The article, original scientific figures and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Existing notices and terms for third-party material still apply. See [the data sources and calculation conventions](observation/SOURCES.md).
