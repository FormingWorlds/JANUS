# Validation: `src/janus/utils/phys.py`

## What this page checks

This page checks the thermodynamic relations of `janus.utils.phys`: the saturation vapour pressure of a gas and the Planck function. The saturation vapour pressure is the partial pressure at which a gas is in equilibrium with its condensate. Validation means that a test runs the code on a case with a known right answer and checks the result within a stated tolerance. If `satvps` is wrong, the condensation curves of the moist adiabats in `GeneralAdiabat` are wrong. Each case below says why the check exists, what it tests, how we know the right answer and why it matters. A box "Test details" ends each case.

## Clausius-Clapeyron saturation pressure

**Why this check exists.** `satvps` evaluates an exponential law. A wrong coefficient or a dropped minus sign in the exponent changes the saturation pressure by large factors without an error message.

**What it tests.** `satvps(T, T0, e0, M, L)` evaluates the integrated Clausius-Clapeyron relation $e(T) = e_0 \exp(-(L / R_v)(1/T - 1/T_0))$, with $R_v = R^* / M$. Here $e_0$ is the saturation pressure at the reference temperature $T_0$, $L$ the latent heat (J/kg) and $M$ the molar mass (g/mol), while $R^* = 1000\,k N_A$ = 8314.46 J kmol$^{-1}$ K$^{-1}$ is the universal gas constant per kilomole, with $k$ the Boltzmann constant and $N_A$ the Avogadro constant, so $R_v$ is in J kg$^{-1}$ K$^{-1}$ when $M$ is in g/mol. The height integrator uses `phys.R_gas` = 8.314 J mol$^{-1}$ K$^{-1}$ instead, because there $M$ is in kg/mol (see [height.md](height.md)). At $T = T_0$ the exponent is exactly zero. So $e(T_0) = e_0$ for any $M$ and $L$. 30 K below $T_0$ the exponent is -2.44, and the test expects $e$ = 53.0 Pa for the water-like coefficient. The test also checks $e(T_0 - 30) < e_0 < e(T_0 + 30)$.

**How we know the right answer.** Both follow from the closed form. The reference point alone does not test $L / R_v$, because the exponent is zero there, so the second point does. A doubled $L / R_v$ gives about 4.6 Pa and a halved one about 180 Pa, both outside the range check of 10 to 100 Pa. A dropped minus sign inverts the temperature response. The ordering check catches it.

**Why it matters.** `GeneralAdiabat.p_sat` builds the saturation curve of each condensing volatile (water, methane, CO$_2$, CO, N$_2$, O$_2$, O$_3$, He, NH$_3$) with `satvps_function`, which calls `satvps`. H$_2$ is forced dry. For water with `water_lookup=True` (off by default), steam tables replace `satvps` above the triple point.

![Saturation pressure from satvps against temperature, with the values at T0 and 30 K below and above it](../assets/validation/janus_phys_satvps.svg#only-light){ width="80%" }
![Saturation pressure from satvps against temperature, with the values at T0 and 30 K below and above it](../assets/validation/janus_phys_satvps_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The line is `satvps` with the inputs of the test ($T_0$ = 273.16 K, $e_0$ = 611 Pa, 18 g/mol, 2.5e6 J/kg) and gives context. The grey band is the 10 to 100 Pa guard. At $T_0$ the code value (circle) must equal $e_0$ (square) to a relative 1e-12. At 30 K below $T_0$ it must be 53.02 Pa to 1 % (square with error bar) and lie in the grey band. At 30 K above $T_0$ it must lie above $e_0$. A pass means that all 3 circles meet these conditions.

??? info "Test details"
    - Reference: Clausius-Clapeyron reference identity plus an off-reference exponent (analytical limit).
    - Tolerance: relative 1e-12 at $T_0$; relative 1e-2 on 53.02 Pa at $T_0 - 30$ K; range check 10 to 100 Pa.
    - Test id: `tests/utils/test_phys.py::test_satvps_returns_reference_pressure_at_reference_temperature`
    - Command: `pytest tests/utils/test_phys.py::test_satvps_returns_reference_pressure_at_reference_temperature`

## Saturation pressure of liquid water at the steam point

**Why this check exists.** `satvpw` computes in dyn/cm$^2$ and multiplies by 0.1 to return Pa. A missing conversion gives a pressure 10 times too large.

**What it tests.** `satvpw(T)` is the Goff-Gratch formula for liquid water, as printed in the Smithsonian Meteorological Tables. At the steam point, 373.16 K, every correction term of the formula is zero, so it returns its base value, $e_{ws}$ = 1013.246 mb = 101324.6 Pa, which the tables give as one standard atmosphere. A range check, $1.00 \times 10^5 < p < 1.02 \times 10^5$ Pa, rejects a value near 1.013e6 Pa from a forgotten conversion. The test also checks that the curve rises from 363.16 K to 383.16 K.

**How we know the right answer.** The Smithsonian Meteorological Tables[^cite-smithsonian] give the formula (Eq. 1 on p. 350) and set its base value at the steam point to 1013.246 mb = 101324.6 Pa, their value of one standard atmosphere. The test asserts this published value; the range check around one atmosphere is a second guard.

**Why it matters.** `satvpg` blends the liquid-water and ice formulae (`satvpw`, `satvpi`) between -20 and 0 °C. No other JANUS module calls these 3 functions, so this check protects them for direct use.

![Saturation pressure of liquid water from satvpw against temperature near the steam point](../assets/validation/janus_phys_satvpw.svg#only-light){ width="80%" }
![Saturation pressure of liquid water from satvpw against temperature near the steam point](../assets/validation/janus_phys_satvpw_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The line is `satvpw` from 355 to 390 K and gives context. The test asserts the code value at 373.16 K (circle) against 101324.6 Pa (square, with its error bar of relative 1e-9, too small to see). The 2 triangles are the values 10 K below and above, which must bracket the circle. A pass means that the circle sits in the square and lies between the triangles.

??? info "Test details"
    - Reference: Smithsonian Meteorological Tables[^cite-smithsonian] (published benchmark).
    - Tolerance: relative 1e-9 on 101324.6 Pa; range check 1.00e5 to 1.02e5 Pa.
    - Test id: `tests/utils/test_phys.py::test_satvpw_matches_one_atm_at_steam_point`
    - Command: `pytest tests/utils/test_phys.py::test_satvpw_matches_one_atm_at_steam_point`
    - Companion test: `tests/utils/test_phys.py::test_satvpw_correction_terms_match_heymsfield_form` checks how the correction terms change with temperature; the steam-point test above checks that they are zero at 373.16 K. `satvpw_Heymsfield` codes the same terms with the base `10**3.0057166` = 1013.24997 mb. At 273.16, 293.16 and 323.16 K the test compares the ratio of each function to its own steam-point value, to a relative 1e-12, and the factor between the 2 functions with `10**3.0057166 / 1013.246`, the coded Heymsfield base over the Goff-Gratch base, to a relative 1e-9. Both codings use the same coefficients, so this test cannot see an error made in both.
    - Command: `pytest tests/utils/test_phys.py::test_satvpw_correction_terms_match_heymsfield_form`

## Planck radiance

**Why this check exists.** The Planck function has a $\nu^3$ prefactor and an exponential in $h\nu / kT$. A wrong power or a wrong constant in either part changes the radiance without an error message.

**What it tests.** $B(\nu, T) = (2 h \nu^3 / c^2) / (\exp(h \nu / k T) - 1)$ is the Planck function of frequency $\nu$, with $h$ the Planck constant, $c$ the speed of light and $k$ the Boltzmann constant. At 5e13 Hz and 300 K the test expects 6.193e-13 W m$^{-2}$ sr$^{-1}$ Hz$^{-1}$. Warming from 300 K to 1500 K at this frequency must raise the radiance by more than 100 times. An overflow clamp caps $h \nu / (k T)$ at 500, so an extreme frequency must return a finite, very small radiance.

**How we know the right answer.** The closed form fixes both the $\nu^3$ prefactor and the exponent. Warming from 300 K to 1500 K multiplies the radiance by about 750, far from the factor of 5 that a radiance linear in temperature would give. So the ratio check tells the exponential Wien tail (the high-frequency side of the Planck curve) apart from a linear error.

**Why it matters.** No JANUS source calls `B`, so this check protects it for direct use.

![Planck radiance at 5e13 Hz against temperature, with the values at 300 and 1500 K](../assets/validation/janus_phys_planck.svg#only-light){ width="80%" }
![Planck radiance at 5e13 Hz against temperature, with the values at 300 and 1500 K](../assets/validation/janus_phys_planck_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Both axes are logarithmic, and the line is `B` at 5e13 Hz from 200 to 2000 K, as context. The test asserts the code value at 300 K (circle) against 6.193e-13 W m$^{-2}$ sr$^{-1}$ Hz$^{-1}$ (square). Its tolerance, a relative 1e-3, is too small to see. The 1500 K circle is 753 times higher. A value at 1e16 Hz is asserted too but is not on this axis. A pass means that the circle at 300 K sits in the square. The circle at 1500 K must be more than 100 times the 300 K value.

??? info "Test details"
    - Reference: Planck closed-form radiance (analytical limit).
    - Tolerance: relative 1e-3 on 6.193e-13 W m$^{-2}$ sr$^{-1}$ Hz$^{-1}$; range check 5e-13 to 7e-13; ratio above 100 for 300 to 1500 K.
    - Test id: `tests/utils/test_phys.py::test_planck_radiance_positive_and_increases_with_temperature`
    - Command: `pytest tests/utils/test_phys.py::test_planck_radiance_positive_and_increases_with_temperature`
    - Companion test: `test_planck_temperature_derivative_positive_and_matches_finite_difference` checks $dB/dT > 0$.

## Related code

- `src/janus/utils/phys.py`: `satvps`, `satvpw`, `satvpi`, and the Planck function `B(nu, T)`; the physical constants `R_gas` and `molar_mass` that the height integrator imports.
- `tests/utils/test_height.py` uses `phys.R_gas` and `phys.molar_mass` in the isothermal scale-height check.

## References

[^cite-smithsonian]: R. J. List, *Smithsonian Meteorological Tables*, 6th revised edition, Smithsonian Institution Press, 1951. The liquid-water (`satvpw`) and ice (`satvpi`) saturation formulae in `phys.py` follow the Smithsonian fits.
