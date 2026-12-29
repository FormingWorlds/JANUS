[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![Docs](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/docs.yaml?branch=main&label=Docs)](https://proteus-framework.org/JANUS/)
[![codecov](https://img.shields.io/codecov/c/github/FormingWorlds/JANUS/main?label=coverage&logo=codecov)](https://app.codecov.io/gh/FormingWorlds/JANUS)
[![Unit Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/tests.yaml?branch=main&label=Unit%20Tests)](https://github.com/FormingWorlds/JANUS/actions/workflows/tests.yaml)
[![Integration Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/nightly.yml?branch=main&label=Integration%20Tests)](https://github.com/FormingWorlds/JANUS/actions/workflows/nightly.yml)

# JANUS

**JANUS** is the 1D convective-radiative atmosphere module of the [PROTEUS](https://proteus-framework.org/PROTEUS) coupled atmosphere-interior evolution framework. It builds the vertical temperature-pressure structure of a rocky-planet or magma-ocean atmosphere and computes its radiative fluxes.

Given a surface temperature and pressure, a set of volatile partial pressures, the instellation, and a spectral file, JANUS constructs the profile along a generalised multi-species moist pseudoadiabat capped by a prescribed stratosphere, then evaluates the shortwave, longwave, and net fluxes with [SOCRATES](https://github.com/FormingWorlds/SOCRATES). It returns the temperature-pressure profile, the tropopause temperature, and the top-of-atmosphere and surface fluxes. Within PROTEUS it is called each step through the `atmos_clim` interface; it is also usable standalone for atmosphere-structure studies.

Named for [Janus](https://en.wikipedia.org/wiki/Janus), the two-faced Roman god of transitions and doorways. Pronounced *jan-us*: *Jan* as in "january", *us* as in the collective pronoun.

## Atmosphere model

- **Generalised moist pseudoadiabat.** The troposphere follows the multi-species pseudoadiabat of Graham et al. (2021)[^cite-graham2021], which lets several volatiles condense together, capped by a prescribed stratosphere above a diagnosed tropopause.
- **Radiative transfer.** Shortwave, longwave, and net fluxes are computed with the SOCRATES correlated-k code over a user-selected spectral file and stellar spectrum.
- **Surface temperature.** Use `MCPA` for a prescribed surface temperature or `MCPA_CBL` to solve for it across a conductive surface layer. `RadConvEqm` computes the moist profile and can also compute a dry profile.

## Documentation

Full documentation is at **[proteus-framework.org/JANUS](https://proteus-framework.org/JANUS/)**, including:

- [Getting started](https://proteus-framework.org/JANUS/getting_started.html): installation and the quickest path to a first run.
- [Tutorial](https://proteus-framework.org/JANUS/Tutorials/first_run.html): a first atmosphere-structure calculation.
- [How-to guides](https://proteus-framework.org/JANUS/How-to/installation.html): install, run the tests, build the documentation.
- [Explanations](https://proteus-framework.org/JANUS/Explanations/model.html): model overview and the testing suite.
- [Validation](https://proteus-framework.org/JANUS/Validation/phys.html): the per-source reference-pinned test inventory.
- [Publications](https://proteus-framework.org/JANUS/Reference/publications.html): the papers that developed and applied JANUS.

## Installation

> **Note:** The standard way of installing JANUS is within the PROTEUS framework, as described in the [PROTEUS installation guide](https://proteus-framework.org/PROTEUS/How-to/installation.html#4-run-the-installer). The steps below are for a standalone installation.

JANUS has one compiled dependency, [SOCRATES](https://github.com/FormingWorlds/SOCRATES), which a helper script clones and builds. **Prerequisites:** `git`, Python 3.11+, a Fortran/C build toolchain (`gfortran`, `gcc`, `make`), and NetCDF tools with NetCDF-Fortran development headers.

```console
git clone https://github.com/FormingWorlds/JANUS.git
cd JANUS

# 1. Build SOCRATES and point RAD_DIR at it (omit the path to use ./socrates)
bash tools/get_socrates.sh /path/to/socrates
export RAD_DIR=/path/to/socrates

# 2. Install JANUS (add ,docs for a local documentation build)
pip install -e '.[develop]'

# 3. Point FWL_DATA at a data directory and download spectral + stellar data
export FWL_DATA=/path/to/fwl_data
janus download spectral
janus download stellar
```

`janus env` prints the resolved locations of `RAD_DIR` and `FWL_DATA`. The `docs` extra pulls in [Zensical](https://zensical.org/) so you can build this documentation locally with `zensical serve`.

## Quick start

Import the solvers from `janus.modules`:

```python
from janus.modules import MCPA, MCPA_CBL, RadConvEqm
```

Each example creates `output/` in the current directory and stops if that path exists. Run each command in its own directory from the root of the JANUS checkout:

```console
mkdir runaway && (cd runaway && python ../examples/demo_runaway_greenhouse.py)
mkdir instellation && (cd instellation && python ../examples/demo_instellation.py)
```

See the [first-run tutorial](https://proteus-framework.org/JANUS/Tutorials/first_run.html) for the full walkthrough.

## Citation

If you use JANUS in published work, please cite Graham et al. (2021)[^cite-graham2021], Lichtenberg et al. (2021)[^cite-lichtenberg2021] and Boukrouche et al. (2021)[^cite-boukrouche2021]. See the [Publications page](https://proteus-framework.org/JANUS/Reference/publications.html) for the full list.

[^cite-lichtenberg2021]: T. Lichtenberg, D. J. Bower, M. Hammond, R. Boukrouche, P. Sanan, S.-M. Tsai, R. T. Pierrehumbert, *[Vertically Resolved Magma Ocean-Protoatmosphere Evolution: H₂, H₂O, CO₂, CH₄, CO, O₂, and N₂ as Primary Absorbers](https://doi.org/10.1029/2020JE006711)*, Journal of Geophysical Research: Planets, 126, e2020JE006711, 2021. [SciX](https://scixplorer.org/abs/2021JGRE..12606711L/abstract).

[^cite-graham2021]: R. J. Graham, T. Lichtenberg, R. Boukrouche, R. T. Pierrehumbert, *[A Multispecies Pseudoadiabat for Simulating Condensable-rich Exoplanet Atmospheres](https://doi.org/10.3847/PSJ/ac214c)*, The Planetary Science Journal, 2, 207, 2021. [SciX](https://scixplorer.org/abs/2021PSJ.....2..207G/abstract).

[^cite-boukrouche2021]: R. Boukrouche, T. Lichtenberg, R. T. Pierrehumbert, *[Beyond Runaway: Initiation of the Post-runaway Greenhouse State on Rocky Exoplanets](https://doi.org/10.3847/1538-4357/ac1345)*, The Astrophysical Journal, 919, 130, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...919..130B/abstract).

## License

[Apache License 2.0](LICENSE.md). JANUS is part of the [PROTEUS framework](https://proteus-framework.org/).
