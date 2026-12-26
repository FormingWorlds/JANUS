# Validation: `src/janus/modules/dry_adiabat_setup.py`

## What this page checks

A dry adiabat describes the temperature of a gas parcel that moves without heat exchange or condensation. This page checks the starting profile for the optional dry calculation. An error there changes the temperatures supplied to the radiation calculation. We check the profile against the conservation of potential temperature. The plot shows where a constant temperature would fail this check. The details box gives the test and tolerance.

## Constant potential temperature along a dry adiabat

**Why this check exists.** A profile that is not an adiabat can still look plausible. An isothermal column, for example from a missing adiabat step, gives a wrong temperature at every level without an error message.

**What it tests.** The potential temperature $\theta$ is the temperature a parcel would reach if moved adiabatically to the surface pressure $p_s$. For an ideal gas with constant heat capacity,

$$\theta=T(p_s/p)^{R/c_p}.$$

Here $T$ is the temperature in K and $p$ is the pressure in Pa. Both the gas constant $R$ and the mixture heat capacity $c_p$ use J/(mol K). Their ratio is dimensionless.

The test uses pure nitrogen. It reconstructs $\theta$ from the interface temperatures `atm.tmpl` and pressures `atm.pl`. Each value must equal the surface temperature $T_s$. The test also requires $0<R/c_p<0.4$.

**How we know the right answer.** A dry adiabat conserves potential temperature (the Poisson relation), which follows from the first law of thermodynamics for an ideal gas. The test also states the wrong answer: an isothermal profile would put $\theta$ more than 50 % above $T_s$ at the low-pressure top.

**Why it matters.** `RadConvEqm` uses this profile only for its optional dry time integration (`cp_dry=True`). The moist calculation uses a separate profile.

![Temperature of the dry adiabat against pressure, with the potential temperature of each level](../assets/validation/janus_dry_adiabat_theta.svg#only-light){ width="80%" }
![Temperature of the dry adiabat against pressure, with the potential temperature of each level](../assets/validation/janus_dry_adiabat_theta_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Temperature in K increases to the right. Pressure in Pa increases downwards on a logarithmic scale. The solid line shows the gas temperature. All potential temperature circles must lie on the dotted 1500 K line within a relative tolerance of $10^{-10}$. The cross marks the potential temperature at the top of an isothermal column, 5604 K. It must lie to the right of $1.5T_s$.

**Known limit.** The test computes $\theta$ with the `Rcp` that the code itself returns, and checks only that it lies between 0 and 0.4. A wrong heat capacity, and so a wrong exponent inside that range, does not fail this test.

??? info "Test details"
    - Reference: Poisson adiabat identity, conservation of potential temperature (analytical limit).
    - Tolerance: relative 1e-10 for $\theta$ against $T_s$ along the column; relative 1e-12 for the surface temperature.
    - Test id: `tests/modules/test_dry_adiabat_setup.py::test_dry_adiabat_conserves_potential_temperature`
    - Command: `pytest tests/modules/test_dry_adiabat_setup.py::test_dry_adiabat_conserves_potential_temperature`
    - Companion test: `test_dry_adiabat_temperature_rises_monotonically_toward_surface` checks a mixture of H₂O, CO₂ and N₂. Interface temperatures must rise towards the surface. The interpolated centre temperatures must be positive and within the range of interface temperatures.

## Related code

`dry_adiabat_atm(atm)` takes mole fractions (`vol_list`), surface temperature and pressure (`ts` and `ps`), and interface and centre pressures (`pl` and `p`). It sets `Rcp` from the mixture heat capacity, fills `tmpl` and interpolates the centre temperatures `tmp`. It returns the same atmosphere object.

- `src/janus/modules/dry_adiabat_setup.py`: the profile builder.
- `src/janus/utils/cp_funcs.py`: the heat capacity `cpv` that sets the $R / c_p$ exponent; see [cp_funcs.md](cp_funcs.md).
