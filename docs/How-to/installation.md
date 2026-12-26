# Installation

For a coupled simulation use the [PROTEUS installation guide](https://proteus-framework.org/PROTEUS/How-to/installation.html). The steps below install JANUS on its own.

## Prerequisites

Use a dedicated Python environment with Python 3.11 or later and pip. The build needs Git, Bash, `make`, C and Fortran compilers, the NetCDF tools and the NetCDF Fortran library with its development files.

- On Ubuntu or Debian, check for `git`, `make`, `gcc`, `gfortran`, `netcdf-bin` and `libnetcdff-dev`.
- On macOS, Homebrew provides `git`, `gcc`, `netcdf` and `netcdf-fortran`.

!!! warning "Check realpath on macOS"
    The build script calls `realpath` before it creates the destination. If the macOS command rejects a missing directory, use GNU `realpath`. The [Homebrew Coreutils page](https://formulae.brew.sh/formula/coreutils) shows how to put its `gnubin` directory first in `PATH`. Leave the destination absent. The script expects an existing directory to contain a SOCRATES checkout and rejects an empty one.

## 1. Get the code

```bash
git clone https://github.com/FormingWorlds/JANUS.git
cd JANUS
```

Run the remaining commands from the JANUS repository root.

## 2. Build SOCRATES

[SOCRATES](https://github.com/FormingWorlds/SOCRATES) calculates the radiative fluxes. The build script clones and compiles it in `socrates/` by default.

!!! warning "Choose a new destination"
    The script deletes an existing SOCRATES checkout at the destination before it clones the code. Choose a new directory if you need to keep that checkout.

```bash
bash tools/get_socrates.sh
export RAD_DIR="$PWD/socrates"
```

For a different destination, pass its absolute path as the first argument and set `RAD_DIR` to that directory. Use an absolute path because the solver can change directory. The build log is `build.log` in the SOCRATES directory.

## 3. Install JANUS

```bash
python -m pip install -e ".[develop]"
```

The editable installation uses your local sources. The `develop` extra includes pytest and the MORS package for stellar evolution.

## 4. Download the data

JANUS uses [fwl-io](https://github.com/FormingWorlds/fwl-io) to fetch and verify spectral files and stellar spectra. Choose a data directory before you download them.

```bash
export FWL_DATA="$PWD/fwl_data"
janus download spectral
janus download stellar
```

The first download fetches Dayspring and Frostflow with 256 bands each and Oak with 318 bands. The second fetches the named stellar spectra. The data occupy versioned directories, for example `atmos_clim/spectral_files/oak/318/r<record-id>` below `FWL_DATA`.

To see the groups and band counts in the shared manifest, run `fwl-io list` and look for `atmos_clim.spectral_files`. Select a group with `-n` and a band count with `-b`. For example, select the 48-band Dayspring file with `-n Dayspring -b 48`. Oak has only one band count (318).

If your data use the old directory layout, run `fwl-io relocate --dry-run` to see which files qualify for relocation. This command moves no files.

## 5. Check the installation

```bash
janus env
test -r "$RAD_DIR/version"
test -x "$RAD_DIR/sbin/Cl_run_cdf"
fwl-io cache check --key atmos_clim.spectral_files.oak.318 --data-root "$FWL_DATA"
```

`janus env` only prints paths. The two shell tests check for a readable version file and an executable radiation script. The last command checks the Oak data. Run the [first example](../Tutorials/first_run.md) to exercise the solver.

## Environment variables

The exports apply to this shell and its child processes. In a new terminal, activate the environment and repeat the exports from the JANUS root.

Without `RAD_DIR`, JANUS looks for a `SOCRATES` folder under the platform's user data directory for `socrates`. Without `FWL_DATA`, JANUS uses the user data directory for `fwl_data`. Typical paths are `~/.local/share/fwl_data` on Linux and `~/Library/Application Support/fwl_data` on macOS.

The fwl-io command line needs `FWL_DATA` or an explicit `--data-root` for operations on local data. If you use the JANUS default, set `FWL_DATA` to the path that `janus env` prints.
