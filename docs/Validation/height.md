# Validation: `src/janus/utils/height.py`

## What this page checks

JANUS uses gravity to convert pressure differences to distances between atmospheric levels. A wrong gravity or pressure step changes the height assigned to a layer in a saved column. We compare gravity with Newton's law and the height span with an isothermal atmosphere. Each plot shows the comparison. The details boxes give the commands and tolerances.

## Surface gravity of the Earth

**Why this check exists.** A wrong power of the radius, for example $1/r$ in place of $1/r^2$, or a wrong constant gives a wrong gravity without an error message.

**What it tests.** `gravity(m, r)` takes mass $m$ in kg and radius $r$ in m. It returns $g=Gm/r^2$ in m/s², where $G$ is the gravitational constant. At Earth's mass of 5.972e24 kg and radius of 6.371e6 m, the expected value is 9.82 m/s² within 0.02 m/s². Doubling the radius must divide gravity by four. Doubling the mass must double gravity.

**How we know the right answer.** The value follows from Newton's law with the Earth's mass and mean radius. It is slightly above 9.81 m/s$^2$. An inverse-linear $1/r$ error would only halve $g$ when the radius doubles. The test tells the 2 laws apart.

**Why it matters.** The surface gravity sets the scale height. That sets the altitude of every level (next case).

![Gravity against distance from the centre of the Earth, with the values at 1 and 2 Earth radii](../assets/validation/janus_height_gravity.svg#only-light){ width="80%" }
![Gravity against distance from the centre of the Earth, with the values at 1 and 2 Earth radii](../assets/validation/janus_height_gravity_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The line is `gravity` for the mass of the Earth from 1 to 3 Earth radii and gives context. The test asserts the code value at 1 Earth radius (left circle) against 9.82 m/s$^2$ (square, with its error bar of 0.02 m/s²). At 2 Earth radii it asserts the code value (right circle) against $g/4$ (square) to a relative 1e-12. It also asserts that this value lies below $g/3$ (dashed line), which rules out an inverse-linear law. The test checks the differences numerically. The plot cannot show a relative difference of 1e-12. That twice the mass gives twice $g$ is asserted too but not drawn.

??? info "Test details"
    - Reference: Earth mass and mean radius, Newtonian inverse-square law (analytical limit).
    - Tolerance: absolute 0.02 m/s$^2$ at the Earth; relative 1e-12 for the radius and mass scalings.
    - Test id: `tests/utils/test_height.py::test_surface_gravity_matches_earth_inverse_square`
    - Command: `pytest tests/utils/test_height.py::test_surface_gravity_matches_earth_inverse_square`
    - Companion test: `test_gravity_rejects_nonpositive_radius` checks that a zero or negative radius raises `ValueError`.

## Height of an isothermal column

**Why this check exists.** The altitude integrator sums a hydrostatic step over the pressure levels. A missing $1/p$ factor in the step moves every altitude.

**What it tests.** `integrate_heights(atm, m_planet, r_planet)` takes the column, planet mass in kg and radius in m. Supply pressures in Pa from the top down, temperatures in K and gas mole fractions. The function steps upwards from the lowest centre. The step from centre $n$ to the next centre above it is

$$\Delta z_n=\frac{R T_n}{M_n g_n}\frac{p_n-p_{n+1}}{p_n}.$$

Here $R$ is the molar gas constant in J/(mol K), $T_n$ the temperature and $M_n$ the mean molar mass in kg/mol. Gravity $g_n$ in m/s² decreases with height. The step uses the fractional drop in pressure $p$, evaluated at the lower level.

The test uses 200 nitrogen levels from 1000 to 100000 Pa at 288 K. It checks the height span, decreasing height with increasing pressure and restoration of the input pressure array.

**How we know the right answer.** For constant temperature and surface gravity $g_s$, hydrostatic balance gives $z=H\ln(p_s/p)$. Here $H=RT/(M g_s)$ is the scale height in m and $p_s$ is the pressure at the lowest centre. At constant gravity the finite pressure steps give a span 1.15% shorter than the integral. With local gravity the shortfall is 0.53%, within the 5% tolerance.

**Why it matters.** A wrong height step shifts every level above it in the saved column.

![Pressure against height of an isothermal nitrogen column, from the code and from the scale height](../assets/validation/janus_height_isothermal_column.svg#only-light){ width="80%" }
![Pressure against height of an isothermal nitrogen column, from the code and from the scale height](../assets/validation/janus_height_isothermal_column_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis gives height above the lowest centre in km. Pressure in Pa increases downwards on a logarithmic scale. The line is $H \ln(p_s/p)$ with the scale height $H$ of the test and gives context. The marks are the heights that `integrate_heights` gives, measured from the lowest level, for every 5th level and for the lowest and highest levels. The test asserts the full height of the column (diamond, 39.87 km) against the height from the scale height (square, 40.09 km). The error bar of the square is the tolerance of 5 %. A pass means that the diamond lies inside the error bar.

**Known limit.** The test computes the analytic span with the same `R_gas`, `molar_mass` and `gravity` that the code uses, so a wrong value of one of these does not fail this test. The gravity case above checks `gravity` on its own.

??? info "Test details"
    - Reference: isothermal hydrostatic column, analytic scale-height integral (analytical limit).
    - Tolerance: relative 0.05 on the total span; the input pressure array identical on return.
    - Test id: `tests/utils/test_height.py::test_integrate_heights_recovers_isothermal_scale_height`
    - Command: `pytest tests/utils/test_height.py::test_integrate_heights_recovers_isothermal_scale_height`
    - Companion test: `test_integrate_heights_flags_blowup_and_returns_bounded_dummy`. A diverging integration is flagged and returns a bounded dummy grid, with the gravity evaluated on it.
    - Companion test: `test_integrate_heights_writes_local_gravity_on_returned_heights` checks `atm.grav_z` at each centre. For planet radius $r$ and centre height $z$, local gravity is $g_s r^2/(r+z)^2$.
    - Companion test: `tests/utils/test_atmosphere_column.py::test_write_ncdf_gravity_matches_written_heights`. The same relation holds through the netCDF writer.

## Related code

The `atmos.write_ncdf` method in `src/janus/utils/atmosphere_column.py` uses the returned centre heights `z` and edge heights `zl` in metres. The third return value, `height_error`, is true if a step or accumulated height exceeds 1e8 m. In that case the centre heights span 0 to 1000 m and have no physical meaning. The file records `height_ok='n'` for this fallback and `height_ok='y'` for a completed integration.

- `src/janus/utils/height.py`: `gravity`, `integrate_heights`.
- [Physical constants](phys.md) in `src/janus/utils/phys.py` supply `G` for gravity, and `R_gas` and `molar_mass` for the pressure steps.
