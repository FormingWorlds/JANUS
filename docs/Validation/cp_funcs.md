# Validation: `src/janus/utils/cp_funcs.py`

## What this page checks

The molar heat capacity at constant pressure, $c_p$, is the energy needed to warm one mole of gas by 1 K. JANUS uses it to calculate how temperature changes with pressure. We check the temperature dependent fit for water vapour against a published table and test its trend at a higher temperature. The plot shows both checks. The details box gives the test and its tolerance.

## Heat capacity of water vapour at 500 K

**Why this check exists.** The function `cpv` can return a constant heat capacity or evaluate a polynomial fit. A wrong coefficient or a mass unit in place of a molar unit changes the result.

**What it tests.** The test calls `cpv('H2O', T, 'T-dependent')` with temperature $T$ in kelvin. This selects the Shomate fit from the National Institute of Standards and Technology (NIST). With $t=T/(1000~\mathrm{K})$ and tabulated coefficients $A$ to $E$, the fit gives

$$c_p=A+Bt+Ct^2+Dt^3+E/t^2.$$

At 500 K, the fit gives 35.218 J/(mol K). The test compares this with 35.22 J/(mol K) and checks that the result lies between 25 and 55 J/(mol K). At 1500 K it only checks that the value exceeds the value at 500 K.

**How we know the right answer.** The NIST-JANAF thermochemical tables of Chase (1998)[^cite-chase1998] give 35.226 J/(mol K) at 500 K in the table of gaseous water (table H-064). This value tells the Shomate branch apart from the flat branch. The flat branch does not rise with temperature.

**Why it matters.** The ratio of the molar gas constant to the mixture heat capacity sets the [dry adiabat](dry_adiabat_setup.md) slope in logarithmic coordinates. JANUS also calculates heat capacity in the isothermal stratosphere.

![Heat capacity of water vapour against temperature from both branches of cpv, with the values at 500 and 1500 K](../assets/validation/janus_cp_h2o_500k.svg#only-light){ width="80%" }
![Heat capacity of water vapour against temperature from both branches of cpv, with the values at 500 and 1500 K](../assets/validation/janus_cp_h2o_500k_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The lines are `cpv` for water vapour, from 300 to 2000 K, and give context. The solid line is the `T-dependent` branch and the dashed line the constant branch. Below 500 K the solid line is flat: the code clamps the temperature to 500 K, the lower limit of the fit. The test asserts the code value at 500 K (circle) against 35.22 J/(mol K) (square, with its error bar of relative 2e-3). The value at 1500 K (triangle) must be higher. A pass means that the circle lies inside the error bar and the triangle lies above the circle.

**Known limit.** The solvers call `cpv` with its default constant gas heat capacity. The test selects the Shomate fit explicitly. This comparison exercises the 500 to 1700 K water fit at 500 and 1500 K. It does not check the higher temperature coefficients.

??? info "Test details"
    - Reference: Shomate coefficients of water vapour from the NIST Chemistry WebBook, which gives Chase (1998) as their source; the value at 500 K from table H-064 of Chase (1998) (published benchmark).
    - Tolerance: relative 2e-3 at 500 K; range check 25 to 55 J/(mol K).
    - Test id: `tests/utils/test_cp_funcs.py::test_water_heat_capacity_matches_nist_shomate_at_500K`
    - Command: `pytest tests/utils/test_cp_funcs.py::test_water_heat_capacity_matches_nist_shomate_at_500K`
    - Companion test: `test_unknown_species_returns_zero_and_known_species_positive`. It checks that, in both branches, an unknown species returns 0.0. It also checks that the constant and Shomate values of CO$_2$ at 500 K are positive and agree to 35 %.

## Related code

- `src/janus/utils/cp_funcs.py` defines `cpv` for gases and `cp_cond` for condensates. The latter defaults to temperature dependence.
- `src/janus/utils/phys.py` supplies the species data for the constant gas values.
- [Heat capacity tests](https://github.com/FormingWorlds/JANUS/blob/main/tests/utils/test_cp_funcs.py) include checks for other gases and condensates.

## References

[^cite-chase1998]: M. W. Chase, Jr., *NIST-JANAF Thermochemical Tables*, 4th edition, Journal of Physical and Chemical Reference Data, Monograph 9, 1-1951, 1998. The value at 500 K is from the table of gaseous water, H-064 ([janaf.nist.gov/tables/H-064.txt](https://janaf.nist.gov/tables/H-064.txt)). Machine-readable Shomate coefficients for individual species are available through the [NIST Chemistry WebBook](https://webbook.nist.gov).
