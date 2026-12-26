[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![Docs](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/docs.yaml?branch=main&label=Docs)](https://proteus-framework.org/JANUS/)
[![codecov](https://img.shields.io/codecov/c/github/FormingWorlds/JANUS/main?label=coverage&logo=codecov)](https://app.codecov.io/gh/FormingWorlds/JANUS)
[![Unit Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/tests.yaml?branch=main&label=Unit%20Tests)](https://github.com/FormingWorlds/JANUS/actions/workflows/tests.yaml)
[![Integration Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/nightly.yml?branch=main&label=Integration%20Tests)](https://github.com/FormingWorlds/JANUS/actions/workflows/nightly.yml)

# JANUS

**JANUS** is the 1D convective-radiative atmosphere module of the [PROTEUS](https://proteus-framework.org/PROTEUS) coupled atmosphere-interior evolution framework. It builds the vertical temperature-pressure structure of a rocky-planet or magma-ocean atmosphere and computes its radiative fluxes.

JANUS computes the temperature, pressure and composition at each level. The moist pseudoadiabat describes how a rising parcel cools as gases condense. Several gases can condense together, as in Graham et al. (2021)[^cite-graham2021]. A prescribed tropopause temperature can set an isothermal upper atmosphere. [SOCRATES](https://github.com/FormingWorlds/SOCRATES) computes shortwave, longwave and net radiative fluxes.

Supply the planet mass and radius, surface temperature, incoming stellar flux at the orbit (instellation) and a spectral file. The `atmos` object holds the atmospheric column. Choose one way to specify its composition. Include `H2O`, `CO2` and `N2` even if one has zero abundance.

- Give mole fractions in `vol_mixing` and the total surface pressure in `P_surf` (Pa).
- Give partial pressures in `vol_partial` (Pa). Their sum sets the surface pressure, overriding `P_surf`.

Leave the other dictionary empty.

The name comes from [Janus](https://en.wikipedia.org/wiki/Janus), the Roman god of transitions and doorways. Pronounce it *jan-us*, as in *January* and *us*.

## Documentation

- [Getting started](https://proteus-framework.org/JANUS/getting_started.html): installation and the quickest path to a first run.
- [Tutorial](https://proteus-framework.org/JANUS/Tutorials/first_run.html): a first atmosphere-structure calculation.
- [How-to guides](https://proteus-framework.org/JANUS/How-to/installation.html): install, run the tests, build the documentation.
- [Explanations](https://proteus-framework.org/JANUS/Explanations/model.html): model overview and the testing suite.
- [Validation](https://proteus-framework.org/JANUS/Validation/phys.html): how the calculations compare with analytical results, published data and stored model outputs.
- [Publications](https://proteus-framework.org/JANUS/Reference/publications.html): the papers that developed and applied JANUS.

## Installation

For coupled runs, follow the [PROTEUS installation guide](https://proteus-framework.org/PROTEUS/How-to/installation.html). For standalone runs, follow the [JANUS installation guide](https://proteus-framework.org/JANUS/How-to/installation.html) to clone the repository, build SOCRATES and download the data.

In a Python environment with SOCRATES available, install the development dependencies from the repository root. Set `RAD_DIR` to the absolute path of the build so it remains valid when a solver changes directory.

```bash
python -m pip install -e ".[develop]"
janus env
```

Check both paths. The command prints the locations of SOCRATES and the data without testing their contents.

See the [documentation guide](https://proteus-framework.org/JANUS/How-to/documentation.html) to preview the site.

## Quick start

```python
from janus.modules import MCPA, MCPA_CBL, RadConvEqm
```

- `MCPA` returns the moist column at a given surface temperature.
- `RadConvEqm` returns `(atm_dry, atm_moist)`. With `cp_dry=False`, the first item is an empty dictionary. The optional dry calculation uses time steps.
- `MCPA_CBL` solves for the steady surface temperature at which conduction through the boundary layer balances the net atmospheric flux. It returns the moist column.

**Save any files you need from `output/` first.** Each example deletes that directory in the current folder before it starts. Run one example at a time from the repository root.

```bash
python examples/demo_runaway_greenhouse.py
```

Inspect the plot of outgoing longwave radiation against surface temperature. Save it before you run the orbital distance example.

```bash
python examples/demo_instellation.py
```

See the [first run tutorial](https://proteus-framework.org/JANUS/Tutorials/first_run.html) for the output files and their interpretation.

## Citation

Cite the JANUS version you used. The [software citation](https://github.com/FormingWorlds/JANUS/blob/main/CITATION.cff) lists the authors and release date. Its DOI identifies the paper on the pseudoadiabat.

For the methods, cite Graham et al. (2021)[^cite-graham2021] for condensation of several gases, Lichtenberg et al. (2021)[^cite-lichtenberg2021] for coupled evolution and Boukrouche et al. (2021)[^cite-boukrouche2021] for steam atmospheres.

## License

[Apache License 2.0](LICENSE.md). JANUS is part of the [PROTEUS framework](https://proteus-framework.org/).

[^cite-graham2021]: R. J. Graham, T. Lichtenberg, R. Boukrouche, R. T. Pierrehumbert, *[A Multispecies Pseudoadiabat for Simulating Condensable-rich Exoplanet Atmospheres](https://doi.org/10.3847/PSJ/ac214c)*, The Planetary Science Journal, 2, 207, 2021. [SciX](https://scixplorer.org/abs/2021PSJ.....2..207G/abstract).

[^cite-lichtenberg2021]: T. Lichtenberg, D. J. Bower, M. Hammond, R. Boukrouche, P. Sanan, S.-M. Tsai, R. T. Pierrehumbert, *[Vertically Resolved Magma Ocean-Protoatmosphere Evolution: H₂, H₂O, CO₂, CH₄, CO, O₂, and N₂ as Primary Absorbers](https://doi.org/10.1029/2020JE006711)*, Journal of Geophysical Research: Planets, 126, e2020JE006711, 2021. [SciX](https://scixplorer.org/abs/2021JGRE..12606711L/abstract).

[^cite-boukrouche2021]: R. Boukrouche, T. Lichtenberg, R. T. Pierrehumbert, *[Beyond Runaway: Initiation of the Post-runaway Greenhouse State on Rocky Exoplanets](https://doi.org/10.3847/1538-4357/ac1345)*, The Astrophysical Journal, 919, 130, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...919..130B/abstract).
