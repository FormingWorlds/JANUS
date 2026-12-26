# Validation: `src/janus/modules/spectral_planck_surface.py`

## What this page checks

A hot surface emits thermal radiation across a range of wavelengths. The function `surf_Planck_nu` estimates the outgoing flux in each spectral band. The test compares the sum with the Stefan-Boltzmann law, which gives the total emission of a blackbody. The plot shows the comparison at two temperatures. The details box gives the tolerances.

## Band-integrated surface flux and the Stefan-Boltzmann law

**Why this check exists.** The surface flux is a sum over bands of a Planck emission with an albedo factor. A wrong band weight or a wrong temperature power gives a wrong flux without an error message.

**What it tests.** The input `atm` supplies surface temperature `ts` in K, dimensionless surface albedo `albedo_s`, band centres `band_centres` and widths `band_widths`. Both spectral arrays must use wavenumber in cm$^{-1}$, the reciprocal of wavelength in centimetres. Convert wavelength bands to wavenumber before use (see [Related code](#related-code)).

For each band, the function evaluates the Planck radiance at the band centre and multiplies by the width. The factor $\pi$ integrates isotropic radiance over the outward hemisphere with the projected area weight. The function multiplies by $1-a$ for albedo $a$ and divides by 1000 to convert erg/(cm² s) to W/m².

The test uses 60000 wavenumbers from 1 to 30000 cm$^{-1}$. Zero albedo gives a blackbody. At surface temperature $T_s=1500$ K the sum must match $\sigma T_s^4$, with $\sigma=5.670374419\times10^{-8}$ W m$^{-2}$ K$^{-4}$.

**How we know the right answer.** Integrating Planck's law over the spectrum gives the Stefan-Boltzmann law. The test divides the flux at 1500 K by the flux at 750 K. The expected ratio is $(1500/750)^4=16$. A cubic law would give 8.

**Why it matters.** The JANUS solvers use SOCRATES for radiative transfer and do not call `surf_Planck_nu`. The unit test checks the band weights and temperature dependence for direct users.

![Band-summed surface flux against surface temperature with the Stefan-Boltzmann law](../assets/validation/janus_spectral_stefan_boltzmann.svg#only-light){ width="80%" }
![Band-summed surface flux against surface temperature with the Stefan-Boltzmann law](../assets/validation/janus_spectral_stefan_boltzmann_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis gives surface temperature in K. The vertical axis gives flux in W/m² on a logarithmic scale. The line shows $(1-a)\sigma T^4$. The circles show band sums at 750 and 1500 K. The square marks the analytical flux at 1500 K. Its relative tolerance of 0.002 is too small to see. The circle at 1500 K must coincide with the square to this precision. The ratio of the two circles must agree with 16 to within 1%.

**Known limit.** The test runs with albedo 0, so it does not check the albedo factor; the companion test does. The test grid is a uniform fine grid, not the band grid of a SOCRATES spectral file.

??? info "Test details"
    - Reference: Stefan-Boltzmann law for a blackbody (analytical limit).
    - Tolerance: relative 2e-3 on the band-integrated flux; relative 1e-2 on the flux ratio of 16 between $T_s$ and $T_s / 2$.
    - Test id: `tests/modules/test_spectral_planck_surface.py::test_band_integrated_surface_flux_matches_stefan_boltzmann`
    - Command: `pytest tests/modules/test_spectral_planck_surface.py::test_band_integrated_surface_flux_matches_stefan_boltzmann`
    - Companion test: `test_surface_flux_scales_with_albedo_and_vanishes_at_unit_albedo` drives the flux to zero at unit albedo and checks the linear $(1 - a)$ response between the end points.

## Related code

An `atmos` column built from `ReadBandEdges` stores centres and widths in nm. Passing these values directly gives an incorrect flux. Convert each wavelength edge $\lambda$ in nm to $10^7/\lambda$ in cm$^{-1}$. Use the midpoint and absolute difference of each pair of converted edges for the centre and width.

- `src/janus/modules/spectral_planck_surface.py`: the surface-flux assembly, with its own Planck formula in wavenumber.
