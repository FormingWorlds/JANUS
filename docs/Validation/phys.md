# Validation: `src/janus/utils/phys.py`

## What this page checks

This page checks 3 relations in `janus.utils.phys`:

- `satvps`, the saturation vapour pressure of a condensing gas, from the Clausius-Clapeyron relation;
- `satvpw`, the saturation vapour pressure over liquid water, from the Goff-Gratch formula;
- `B`, the Planck function.

The saturation vapour pressure is the partial pressure at which a gas is in equilibrium with its condensate. Validation means that a test runs the code on a case with a known right answer and checks the result within a stated tolerance. If `satvps` is wrong, the condensation curves of the moist adiabats in `GeneralAdiabat` are wrong. No JANUS module outside `phys.py` calls `satvpw` or `B`, so their checks protect them for direct use. Each case below says why the check exists, what it tests, how we know the right answer and why it matters. A box "Test details" ends each case.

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

**Why this check exists.** `satvpw` computes in dyn/cm$^2$ and multiplies by 0.1 to return Pa. A missing conversion gives a pressure 10 times too large. A bracket in the wrong place in the last correction term (formula below) moves the value by about 0.19 %.

**What it tests.** `satvpw(T)` is the Goff-Gratch formula for liquid water, as printed in the Smithsonian Meteorological Tables:

$$\log_{10} e = a + b + c + d + \log_{10} e_{ws},$$

$$a = -7.90298\left(\frac{T_s}{T} - 1\right), \quad b = 5.02808 \log_{10}\frac{T_s}{T},$$

$$c = -1.3816\times10^{-7}\left(10^{11.344\,(1 - T/T_s)} - 1\right), \quad d = 8.1328\times10^{-3}\left(10^{-3.49149\,(T_s/T - 1)} - 1\right).$$

Here $e$ is the saturation pressure in millibar (mb, 1 mb = 100 Pa), $T$ the temperature in K, $T_s$ = 373.16 K the steam point, $e_{ws}$ = 1013.246 mb the base value and $x$ the exponent of 10 in $c$ and $d$. At $T = T_s$ the terms $a$, $b$, $c$ and $d$ are all zero, so the formula returns $e = e_{ws}$ = 1013.246 mb, which the tables give as one standard atmosphere. The code holds $e_{ws}$ as 1013246 dyn/cm$^2$ (1 mb = 1000 dyn/cm$^2$) and multiplies by 0.1 to return 101324.6 Pa. A range check, $1.00 \times 10^5 < p < 1.02 \times 10^5$ Pa, rejects a value near 1.013e6 Pa from a forgotten conversion. The test also checks that the curve rises from 363.16 K to 383.16 K.

**How we know the right answer.** List (1968)[^cite-list1968], the Smithsonian Meteorological Tables, gives the formula (Eq. 1 on p. 350) and sets its base value at the steam point to 1013.246 mb = 101324.6 Pa, its value of one standard atmosphere, 0.4 Pa (4 ppm) below the present standard atmosphere of 101325 Pa. The test asserts this published value; the range check around one atmosphere is a second guard.

**Why it matters.** `satvpg` blends the liquid-water and ice formulae (`satvpw`, `satvpi`) between -20 and 0 °C. No other JANUS module calls these 3 functions, so this check protects them for direct use.

![Saturation pressure of liquid water from satvpw against temperature near the steam point](../assets/validation/janus_phys_satvpw.svg#only-light){ width="80%" }
![Saturation pressure of liquid water from satvpw against temperature near the steam point](../assets/validation/janus_phys_satvpw_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The line is `satvpw` from 355 to 390 K and gives context. The test asserts the code value at 373.16 K (circle) against 101324.6 Pa (square, with its error bar of relative 1e-9, too small to see). The 2 triangles are the values 10 K below and above; the lower one must lie below the circle and the upper one above it. A pass means that the circle sits in the square and lies between the triangles.

??? info "Test details"
    - Reference: Smithsonian Meteorological Tables, List (1968), Eq. 1 on p. 350 (published benchmark).
    - Tolerance: relative 1e-9 on 101324.6 Pa; range check 1.00e5 to 1.02e5 Pa.
    - Test id: `tests/utils/test_phys.py::test_satvpw_matches_one_atm_at_steam_point`
    - Command: `pytest tests/utils/test_phys.py::test_satvpw_matches_one_atm_at_steam_point`

## Saturation pressure of liquid water at 0 and 40 °C

**Why this check exists.** The 4 terms $a$ to $d$ of the Goff-Gratch formula are zero at the steam point, so a dropped correction term $c$ or $d$, or a flipped sign in it, does not change the value there and the steam-point check cannot see it. Such a fault changes the pressure below 100 °C by up to a few percent.

**What it tests.** The test compares `satvpw` with 2 values of Table 94 of the Smithsonian Meteorological Tables, the saturation vapour pressure over water: 6.1078 mb at 0 °C and 73.777 mb at 40 °C (p. 352). The tables set the ice point (0 °C) at 273.16 K, so the test evaluates `satvpw` at 273.16 K and 313.16 K. The code gives 6.107798 mb and 73.777418 mb.

**How we know the right answer.** List (1968)[^cite-list1968] computes the values of Table 94 for each half degree from Eq. 1 on p. 350, except a few values above 100 °C. The values between the half degrees are interpolated; 0 and 40 °C are half-degree values, so they come from Eq. 1 directly. These printed values are independent of the code.

A printed value is rounded, so it can differ from Eq. 1 by up to half a unit of its last digit. A comparison of 24 printed values (0 °C and 28 to 50 °C) with Eq. 1 finds one, at 35 °C, that lies 1.07 half units away, more than rounding alone gives. The test therefore allows 1 unit of the last digit, not half a unit: 1e-4 mb at 0 °C and 1e-3 mb at 40 °C, a relative 1.6e-5 and 1.4e-5. A wrong term misses the 0 °C value by much more:

- dropped $c$ term: relative 3.5e-4;
- $c$ with the wrong sign: 7.0e-4;
- dropped $d$ term: 1.8e-2;
- $d$ with the wrong sign: 3.6e-2;
- a bracket in the wrong place in $c$ and $d$, $10^{x-1}$ in place of $10^{x} - 1$: 1.8e-2.

**Known limit.** A last-digit error in a coefficient changes the values by less than the tolerance, so the assertions of this test cannot detect it. The companion test `test_satvpw_correction_terms_match_heymsfield_form` (see "Test details") detects such an error when it is made in only 1 of the 2 codings.

**Why it matters.** Below 100 °C the terms $c$ and $d$ are not zero, so a fault in them changes the value of `satvpw`. `satvpg` uses `satvpw` above 0 °C and blends it with `satvpi` from -20 to 0 °C.

![Relative difference between satvpw and Table 94 at 273.16 and 313.16 K, with the tolerance of 1 unit of the last printed digit](../assets/validation/janus_phys_satvpw_table94.svg#only-light){ width="80%" }
![Relative difference between satvpw and Table 94 at 273.16 and 313.16 K, with the tolerance of 1 unit of the last printed digit](../assets/validation/janus_phys_satvpw_table94_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The vertical axis is the relative difference code / table - 1, in parts per million (ppm). The squares mark the 2 table values on the zero line. Their error bars show the tolerance of 1 unit of the last printed digit, about ±16 ppm at 273.16 K and ±14 ppm at 313.16 K. The circles are the code values, -0.4 ppm at 273.16 K and +5.7 ppm at 313.16 K. A pass means that each circle lies inside its error bar.

??? info "Test details"
    - Reference: Smithsonian Meteorological Tables, List (1968), Table 94, p. 352 (published benchmark).
    - Tolerance: 1e-4 mb at 0 °C and 1e-3 mb at 40 °C (1 unit of the last printed digit); companion test: relative 1e-12 on the ratios to the steam-point values and 1e-9 on the factor between the 2 functions.
    - Test id: `tests/utils/test_phys.py::test_satvpw_matches_smithsonian_table_94`
    - Command: `pytest tests/utils/test_phys.py::test_satvpw_matches_smithsonian_table_94`
    - Companion test: `test_satvpw_correction_terms_match_heymsfield_form` compares `satvpw` with `satvpw_Heymsfield`, a second coding of the same terms with a base of 1013.24997 mb, at 273.16, 293.16 and 323.16 K. It catches an error in 1 of the 2 codings, not an error in both.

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

- `src/janus/utils/phys.py`: `satvps`, `satvpw`, `satvpw_Heymsfield`, `satvpi`, and the Planck function `B(nu, T)`; the physical constants `R_gas` and `molar_mass` that the height integrator imports.
- `tests/utils/test_height.py` uses `phys.R_gas` and `phys.molar_mass` in the isothermal scale-height check.

## References

[^cite-list1968]: R. J. List, *Smithsonian Meteorological Tables*, 6th revised edition, Smithsonian Miscellaneous Collections, 114, Smithsonian Institution Press, 1949, fourth reprint 1968 (scan: <https://archive.org/details/smithsonianmisce1141949smit>). The liquid-water (`satvpw`) and ice (`satvpi`) saturation formulae in `phys.py` follow the Goff-Gratch formulae, Eqs. (1) and (2) on p. 350; Table 94 on pp. 351 to 353 gives the pressure over water.
