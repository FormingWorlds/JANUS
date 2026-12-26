# Validation: `src/janus/modules/solve_pt.py`

## What this page checks

JANUS computes the radiative fluxes that set the cooling rate of a planet. `RadConvEqm` uses a prescribed surface temperature here. `MCPA_CBL` finds the temperature that balances conduction and radiation.

The plots compare the results with stored JANUS outputs. These tests detect changes larger than the tolerances in the details boxes. They cannot detect errors common to both calculations.

Both commands require the [development installation](../How-to/installation.md), a compiled SOCRATES tree, the Oak spectral file and the named solar spectrum. The tests use MORS to obtain the Baraffe stellar tracks. Without MORS, pytest skips both modules.

## Outgoing radiation along the runaway greenhouse

**Why this check exists.** A change to the temperature profile or gas absorption can change the amount of energy that escapes to space.

**What it tests.** `RadConvEqm` returns a pair of dry and moist atmosphere states. With `cp_dry=False` the dry entry is empty. The solver builds a moist profile for the specified surface temperature and evaluates the radiation. It does not iterate towards radiative equilibrium in this case.

The test reads outgoing longwave radiation (OLR) from `atm_moist.LW_flux_up[0]` at the top of a pure steam column. It uses surface temperatures of 200, 1705.3 and 2800 K. A check for finite flux rejects undefined values. A separate positivity check rejects zero and negative fluxes.

**How we know the right answer.** The numerical references come from JANUS with SOCRATES 2607.3. Nakajima et al. (1992)[^cite-nakajima1992] and Goldblatt et al. (2013)[^cite-goldblatt2013] describe the radiation limit that gives the curve its plateau. The test compares with the stored model values. The [first run](../Tutorials/first_run.md) shows the shape of the curve between the test points.

**Why it matters.** The outgoing flux controls how much heat a steam atmosphere can lose at a given surface temperature.

![Outgoing longwave radiation against surface temperature, with the 3 stored values and the code value at 200 K](../assets/validation/janus_runaway_olr_200k.svg#only-light){ width="80%" }
![Outgoing longwave radiation against surface temperature, with the 3 stored values and the code value at 200 K](../assets/validation/janus_runaway_olr_200k_dark.svg#only-dark){ width="80%" }

![Outgoing longwave radiation against surface temperature, with the 3 stored values and the code value at 1705 K](../assets/validation/janus_runaway_olr_1705k.svg#only-light){ width="80%" }
![Outgoing longwave radiation against surface temperature, with the 3 stored values and the code value at 1705 K](../assets/validation/janus_runaway_olr_1705k_dark.svg#only-dark){ width="80%" }

![Outgoing longwave radiation against surface temperature, with the 3 stored values and the code value at 2800 K](../assets/validation/janus_runaway_olr_2800k.svg#only-light){ width="80%" }
![Outgoing longwave radiation against surface temperature, with the 3 stored values and the code value at 2800 K](../assets/validation/janus_runaway_olr_2800k_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis gives surface temperature in K. The vertical axis gives OLR in W/m² on a logarithmic scale. The grey squares mark 90.74, 279.03 and 6583.90 W/m². In each plot the larger square identifies the case under test. The result circle must coincide with it. The relative tolerance of 1e-5 is too small to see.

**Known limit.** The three samples cannot establish the shape of the entire curve. The test skips the temperatures in the commented rows. This test exercises neither the dry adiabat nor the separate moist adjustment routine.

??? info "Test details"
    - Reference: stored OLR along the pure-steam runaway-greenhouse curve (regression pin of the JANUS + SOCRATES pipeline, at the SOCRATES version in `tests/helpers/__init__.py`): 90.7448, 279.030 and 6583.90 W/m$^2$ at 200, 1705.3 and 2800 K.
    - Tolerance: relative 1e-5, absolute 0.
    - Test id: `tests/test_runaway_greenhouse.py::test_runaway_greenhouse`
    - Command: `pytest tests/test_runaway_greenhouse.py::test_runaway_greenhouse` (needs SOCRATES)

## Fluxes against orbital distance

**Why this check exists.** `MCPA_CBL` finds the surface temperature at which conduction through a surface layer balances the net atmospheric flux. An error in the incident stellar flux can change this temperature.

**What it tests.** The test uses a steam atmosphere at 0.3 and 1.4 astronomical units (au) from the star. It sets the tropopause temperature before the solve. The solver returns one atmosphere object. The test checks that both temperatures are positive and that all five values are finite.

| Quantity | Field | Unit | 0.3 au | 1.4 au |
| --- | --- | --- | ---: | ---: |
| Downward shortwave flux at the top | `SW_flux_down[0]` | W/m² | 2342.9661 | 107.58520 |
| Upward longwave flux at the top | `LW_flux_up[0]` | W/m² | 1945.7766 | 417.12155 |
| Net upward flux at the top | `net_flux[0]` | W/m² | -44.875244 | 325.71954 |
| Surface temperature | `ts` | K | 3000.2244 | 2998.3714 |
| Tropopause temperature | `trppT` | K | 419.57014 | 194.22323 |

**How we know the right answer.** The table gives the stored results of the two runs. The downward shortwave flux in W/m² falls with the inverse square of orbital distance. Its ratio $2342.9661/107.58520$ and the squared distance ratio $(1.4~\mathrm{au}/0.3~\mathrm{au})^2$ both round to 21.78. The test checks each value separately.

**Why it matters.** A negative net upward flux means the planet absorbs more radiation than it emits. The two cases have opposite signs.

![Ratio of the code value to the stored value for the 5 quantities of the instellation test at 0.3 au](../assets/validation/janus_instellation_0p3au.svg#only-light){ width="80%" }
![Ratio of the code value to the stored value for the 5 quantities of the instellation test at 0.3 au](../assets/validation/janus_instellation_0p3au_dark.svg#only-dark){ width="80%" }

![Ratio of the code value to the stored value for the 5 quantities of the instellation test at 1.4 au](../assets/validation/janus_instellation_1p4au.svg#only-light){ width="80%" }
![Ratio of the code value to the stored value for the 5 quantities of the instellation test at 1.4 au](../assets/validation/janus_instellation_1p4au_dark.svg#only-dark){ width="80%" }

**How to read the plot.** There is one plot for each of the 2 orbital distances, 0.3 and 1.4 au. Each mark is one of the 5 quantities divided by its stored value. SW down, LW up and net are the downward shortwave, upward longwave and net fluxes at the top of the atmosphere. Ts is the surface temperature and T trop the tropopause temperature. The test asserts each to a relative 1e-5, too small to see on this axis. A pass means that every mark lies on the dotted line at 1.

**Known limit.** The test compares both distances with stored model outputs. It skips the distances in the commented rows. It does not test the law for the tropopause temperature independently. The third solver, `MCPA`, has a unit test with a mock in `tests/modules/test_solve_pt.py` and no stored SOCRATES result.

??? info "Test details"
    - Reference: stored top-of-atmosphere fluxes, surface temperature and tropopause temperature at 0.3 and 1.4 au (regression pin of the JANUS + SOCRATES pipeline, at the SOCRATES version in `tests/helpers/__init__.py`).
    - Tolerance: relative 1e-5, absolute 0.
    - Test id: `tests/test_instellation.py::test_instellation`
    - Command: `pytest tests/test_instellation.py::test_instellation` (needs SOCRATES)

## Related code

- `src/janus/modules/solve_pt.py`: `RadConvEqm`, `MCPA_CBL`.
- `src/janus/modules/dry_adiabat_setup.py`, `src/janus/modules/moist_adjustment_H2O.py`: column steps that `RadConvEqm` reaches only with `cp_dry=True` (and, for `moist_adj`, `pure_steam_adj=True`); see [dry_adiabat_setup.md](dry_adiabat_setup.md) and [moist_adjustment_H2O.md](moist_adjustment_H2O.md).
- `tests/helpers/`: the shared column-setup fixtures of these tests. They import the MORS package, so each test module skips when MORS is not installed.

## References

Goldblatt et al. (2013) calculate the radiation limit with line by line spectral resolution.

[^cite-nakajima1992]: S. Nakajima, Y.-Y. Hayashi, Y. Abe, *[A Study on the “Runaway Greenhouse Effect” with a One-Dimensional Radiative-Convective Equilibrium Model](https://doi.org/10.1175/1520-0469(1992)049%3C2256:ASOTGE%3E2.0.CO;2)*, Journal of the Atmospheric Sciences, 49, 2256-2266, 1992. [SciX](https://scixplorer.org/abs/1992JAtS...49.2256N/abstract).

[^cite-goldblatt2013]: C. Goldblatt, T. D. Robinson, K. J. Zahnle, D. Crisp, *[Low simulated radiation limit for runaway greenhouse climates](https://doi.org/10.1038/ngeo1892)*, Nature Geoscience, 6, 661-667, 2013. [SciX](https://scixplorer.org/abs/2013NatGe...6..661G/abstract).
