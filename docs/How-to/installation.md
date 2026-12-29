# Installation

This page describes a manual developer installation of JANUS and SOCRATES.

!!! note
    The standard way of installing JANUS is within the PROTEUS Framework, as described in the [PROTEUS installation guide](https://proteus-framework.org/PROTEUS/How-to/installation.html#4-run-the-installer). Only use the guide below for a standalone installation of JANUS.

!!! info "Prerequisites"
    - `git`
    - Python 3.11+
    - a Fortran/C build toolchain (`gfortran`, `gcc`, `make`)
    - NetCDF tools and NetCDF-Fortran development headers/libraries
    - optional but recommended: Conda

    Typical installation commands:

    === "Ubuntu / Debian"

        ```bash
        sudo apt install libnetcdff-dev gfortran
        ```

    === "Fedora / RedHat"

        ```bash
        sudo dnf install gcc gcc-gfortran gcc-c++ netcdf netcdf-fortran netcdf-fortran-devel \
            lapack lapack-devel lapack-static
        ```

    === "macOS (Homebrew)"

        ```bash
        brew install git gcc netcdf netcdf-fortran
        ```

    === "macOS (MacPorts)"

        ```bash
        sudo port install netcdf-fortran +gcc8 wget gcc13
        ```

## 0. Create a Conda environment [optional]

Using a dedicated Conda environment helps avoid dependency conflicts.

```console
conda create -n janus python=3.11 -y
conda activate janus
```

## 1. Install SOCRATES

Clone JANUS and enter the checkout before you run the SOCRATES installer.

```console
git clone https://github.com/FormingWorlds/JANUS.git
cd JANUS
```

!!! warning
    Use a new directory for [SOCRATES](https://github.com/FormingWorlds/SOCRATES).
    The installer can delete an existing SOCRATES checkout at the target path.

```console
bash tools/get_socrates.sh /path/to/socrates
```

The installer clones and compiles SOCRATES. Set `RAD_DIR` in the current shell
before you run the download commands. Add the same export to `~/.bashrc` or
`~/.zshrc` for future sessions.

```console
export RAD_DIR=/path/to/socrates
```

!!! tip "Custom install path"
    The script accepts an optional path argument. If omitted, SOCRATES is cloned
    into a `socrates/` subdirectory of the current working directory.

!!! tip "Running tests with a custom SOCRATES path"
    You can override `RAD_DIR` for a single command without modifying your shell profile:

    ```console
    RAD_DIR=/path/to/socrates pytest
    ```

## 2. Install JANUS

```console
pip install -e .
```

## 3. Download JANUS data

Data is downloaded through [fwl-io](https://github.com/FormingWorlds/fwl-io) from its Zenodo records, with their DataverseNL mirrors as the fallback, and checked against the registry fwl-io ships. It lands in a version directory below `$FWL_DATA`, for example `atmos_clim/spectral_files/oak/318/r<record-id>`. A `$FWL_DATA/spectral_files` or `$FWL_DATA/stellar_spectra/Named` folder from an older JANUS is moved into this layout by `fwl-io relocate`.

Set `FWL_DATA` to define where spectral and stellar data are stored:

```console
export FWL_DATA=/path/to/fwl_data
```

Download the default datasets:

```console
janus download spectral
janus download stellar
```

To download a specific spectral dataset with a given number of bands:

```console
janus download spectral -n Frostflow -b 4096
```

The selectable groups are the spectral-file datasets of the fwl-io shared manifest, listed by `fwl-io list` under `atmos_clim.spectral_files`. Stellar spectra are fetched by `janus download stellar`.

## 4. Verify installation

Inspect active environment paths with:

```console
janus env
```

This prints the resolved locations of `RAD_DIR` and `FWL_DATA`.

---

## Environment variables

### `RAD_DIR`

Points to the compiled SOCRATES directory. JANUS will not function without this.
Set it in your shell profile as shown in step 1, or export it inline:

```console
export RAD_DIR=/path/to/socrates
```

### `FWL_DATA`

JANUS stores spectral and stellar data in the platform data directory by default.
On macOS this is usually `~/Library/Application Support/fwl_data`. Run `janus env`
to see the path. Set `FWL_DATA` to use another directory:

```console
export FWL_DATA=/path/to/fwl_data
```

The `fwl-io` commands, such as `fwl-io relocate`, do not use this default: they read `FWL_DATA` or take `--data-root`. If you use the default location, set `FWL_DATA` to the folder `janus env` prints before you run them.
