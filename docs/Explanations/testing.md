# Testing suite

[![tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/JANUS/badges/tests-total.json)](https://proteus-framework.org/validation)
[![unit tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/JANUS/badges/tests-unit.json)](https://proteus-framework.org/validation)
[![integration tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/JANUS/badges/tests-integration.json)](https://proteus-framework.org/validation)
[![Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/JANUS/tests.yaml?branch=main&label=CI)](https://github.com/FormingWorlds/JANUS/actions/workflows/tests.yaml)
[![coverage](https://codecov.io/gh/FormingWorlds/JANUS/branch/main/graph/badge.svg)](https://app.codecov.io/gh/FormingWorlds/JANUS)

## Which tests run?

A test can compare a calculation with a physical law or detect a change in a stored model result. These comparisons answer different questions. For example, a run can reproduce a stored flux even if both calculations use the same incorrect gas profile.

The [test guide](../How-to/test.md) gives the commands. Install the `develop` extra and build SOCRATES first. Collection imports the radiation environment even for a selection of unit tests. Use an absolute `RAD_DIR`. Check the data path with `janus env` and fetch Oak before an offline run.

## The four test tiers

Each test module declares one tier and a timeout. Individual tests can carry additional markers. The timeout limits the duration of a test.

| Tier | Typical calculation | Timeout | Workflow |
| --- | --- | ---: | --- |
| `unit` | A formula, a file or a Python interface | 30 s | Pull request and nightly |
| `smoke` | A short run with SOCRATES | 60 s | Pull request and nightly |
| `integration` | A complete column with radiation | 300 s | Nightly |
| `slow` | Longer calculations, currently no tests | 3600 s | Nightly |

For example, a unit test module declares its tier at the top of the file.

```python
import pytest

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
```

The workflow for pull requests installs `.[develop]` on Ubuntu with Python 3.11, 3.12 and 3.13. It checks the markers, test quality and coverage settings. It fetches the Oak spectral data before pytest runs with `FWL_IO_OFFLINE=1`. The selection is `(unit or smoke) and not skip and not slow and not integration`.

The nightly workflow runs `(unit or smoke or integration or slow) and not skip`. It prepares the named stellar spectra and MORS data as well as Oak.

## What a physics test checks

A physical invariant is a relation that must hold for the chosen input. Mark the individual test with `physics_invariant` when it checks one of these relations.

- Balance between pressure and the weight of the overlying gas.
- Positive temperature or a bounded mole fraction.
- Decreasing gravity with increasing radius.
- Agreement with a known value within a tolerance that excludes a plausible mistake.

### Reference comparisons

A `reference_pinned` test compares the result with a specified value or relation. The reference can come from measurements, an analytical solution or a second implementation. The solver tests use stored outputs to detect changes.

`RadConvEqm` builds a moist column at the supplied surface temperature. `MCPA_CBL` finds the surface temperature that balances conduction and radiation. Neither comparison with stored outputs establishes that the atmospheric model describes a particular planet.

The table lists selected tests. Use the collection command in the [test guide](../How-to/test.md) for the full list. The heat capacity comparison calls `cpv('H2O', T, 'T-dependent')` explicitly to select the Shomate fit.

| Source | Anchor | Test |
|---|---|---|
| [`utils/phys.py`](../Validation/phys.md) | `satvps(T0) = e0` Clausius-Clapeyron identity; Goff-Gratch `satvpw` steam point at 1 atm and its values at 0 and 40 °C against Smithsonian Table 94; Planck closed-form radiance 6.193e-13 W m-2 sr-1 Hz-1 at 5e13 Hz and 300 K; CODATA fundamental-constant self-consistency; molar masses cross-checked against the gas objects | `tests/utils/test_phys.py::test_satvps_returns_reference_pressure_at_reference_temperature`, `::test_satvpw_matches_one_atm_at_steam_point`, `::test_satvpw_matches_smithsonian_table_94`, `::test_planck_radiance_positive_and_increases_with_temperature`, `::test_fundamental_constants_are_codata_self_consistent`, `::test_molar_masses_agree_between_lookup_table_and_gas_objects` |
| [`utils/height.py`](../Validation/height.md) | Earth inverse-square gravity; isothermal scale-height integral | `tests/utils/test_height.py::test_surface_gravity_matches_earth_inverse_square`, `::test_integrate_heights_recovers_isothermal_scale_height` |
| [`utils/cp_funcs.py`](../Validation/cp_funcs.md) | NIST-JANAF Shomate water-vapour heat capacity at 500 K | `tests/utils/test_cp_funcs.py::test_water_heat_capacity_matches_nist_shomate_at_500K` |
| [`modules/spectral_planck_surface.py`](../Validation/spectral_planck_surface.md) | grey Stefan-Boltzmann surface limit | `tests/modules/test_spectral_planck_surface.py::test_band_integrated_surface_flux_matches_stefan_boltzmann` |
| [`modules/moist_adjustment_H2O.py`](../Validation/moist_adjustment_H2O.md) | reference temperature of 273.15 K at 611.657 Pa and the constant-latent-heat Clausius-Clapeyron inversion | `tests/modules/test_moist_adjustment_H2O.py::test_dew_point_target_matches_clausius_clapeyron_reference` |
| [`modules/dry_adiabat_setup.py`](../Validation/dry_adiabat_setup.md) | Poisson potential-temperature identity | `tests/modules/test_dry_adiabat_setup.py::test_dry_adiabat_conserves_potential_temperature` |
| [`modules/solve_pt.py`](../Validation/solve_pt.md) (pipeline) | stored outgoing longwave radiation and fluxes at two orbital distances | `tests/test_runaway_greenhouse.py::test_runaway_greenhouse`, `tests/test_instellation.py::test_instellation` |

## Where to put a test

The `PHYSICS_SOURCES` dictionary in `tools/check_test_quality.py` pairs each physics source under `src/janus/` with a test module. Add both paths when you extend the list. Record the first reference case on a matching Validation page.

| Source | Test |
|---|---|
| `src/janus/utils/phys.py` | `tests/utils/test_phys.py` |
| `src/janus/utils/height.py` | `tests/utils/test_height.py` |
| `src/janus/utils/cp_funcs.py` | `tests/utils/test_cp_funcs.py` |
| `src/janus/modules/spectral_planck_surface.py` | `tests/modules/test_spectral_planck_surface.py` |
| `src/janus/modules/moist_adjustment_H2O.py` | `tests/modules/test_moist_adjustment_H2O.py` |
| `src/janus/modules/dry_adiabat_setup.py` | `tests/modules/test_dry_adiabat_setup.py` |

The solver tests in `tests/test_runaway_greenhouse.py` and `tests/test_instellation.py` span several modules. They sit at the root of `tests/`, as do `test_constants.py` and `test_code.py`.

## Test quality checks

`tools/validate_test_structure.sh` rejects a missing tier or multiple tiers in one module. A missing source counterpart gives a warning.

`tools/check_test_quality.py` inspects the syntax of tests without running them. The `--check` option compares the counts below with `tools/test_quality_baseline.json`. An increase for any rule fails the pull request check.

| Rule | What the check reports |
| --- | --- |
| `missing_module_pytestmark` | No module marker |
| `missing_docstring` | No test docstring |
| `no_assertions` or `single_assert` | Fewer than two checks |
| `weak_assert_*` | A weak check in isolation, such as a check for a nonempty result |
| `float_eq_literal` | Equality with a nonzero floating point literal. Integers and `0.0` are exempt. |
| `missing_importorskip` | A module imports `hypothesis` or `mors` without a corresponding `pytest.importorskip` |

A `pytest.raises` context counts as one check. Its `match=` pattern adds a second check on the message. Use a pattern only when the message identifies the failure you expect.

The separate `--physics-invariant-status` report lists tests without an invariant marker or recognised property check. The `--reference-pinned-status` report lists sources without a marked reference test. The pull request workflow runs neither report.

## Coverage and test counts

Both coverage thresholds in `pyproject.toml` are 90%. Pull requests use `tool.janus.coverage_fast.fail_under`. Nightly runs use `tool.coverage.report.fail_under`. A separate pull request check rejects a full threshold below the smaller of the base threshold and 90%.

The test count badges use the collection rules in `tools/generate_test_badges.py`. The total excludes skipped tests. The integration badge combines smoke, integration and slow tests, so some of its tests also run on pull requests. The [PROTEUS validation page](https://proteus-framework.org/validation) uses the same badge data.
