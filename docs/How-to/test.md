# Run and build tests

## Prerequisites

Complete the [standalone installation](installation.md), including the `develop` extra. Run these commands from the repository root. Several tests import the radiation environment during collection, before pytest selects tests. Set `RAD_DIR` to the absolute path of a compiled SOCRATES tree first.

```bash
janus env
janus download spectral -n Oak
```

Oak is a file of gas absorption data for 318 spectral bands. JANUS uses the data directory printed by `janus env` if you omit `FWL_DATA`.

## Running the tests

The pull request workflow checks unit tests and short runs with SOCRATES. It first fetches Oak through fwl-io, the data download library. To run the same selection with the same minimum coverage, run the following command.

```bash
FWL_IO_OFFLINE=1 pytest -m "(unit or smoke) and not skip and not slow and not integration" --cov=janus --cov-fail-under=90.0
```

The offline flag applies to this command. A missing file that fwl-io needs raises `OfflineDataError`. If a new test needs more data, update the cache key and fetch step in `.github/workflows/tests.yaml` and check `tests/test_pr_workflow.py`.

The SOCRATES source download in `src/janus/socrates.py` uses HTTP directly. Its unit tests replace the network call with a mock.

To work on one file or inspect the available tests, choose one of these commands.

```bash
pytest tests/utils/test_phys.py
pytest --collect-only -q
```

The nightly workflow also selects `integration` and `slow`. The integration cases use the named stellar spectra and MORS evolution tracks. No test currently carries the `slow` marker. A selection with no matching tests gives pytest exit code 5.

See the [testing overview](../Explanations/testing.md) for the marker definitions, reference cases and coverage thresholds.

## Adding a test

1. Mirror `src/janus/<subdir>/<file>.py` in `tests/<subdir>/test_<file>.py`. For a source directly under `src/janus/`, use `tests/test_<file>.py`. Avoid duplicate test filenames in different directories to prevent import collisions.
2. Name the source in the module docstring. Give the module one tier and a timeout. Describe the physical case in each test docstring.
3. Use at least two meaningful checks. A bare `pytest.raises` context counts as one. A `match=` pattern that checks the error message adds another.
4. Compare floating point results with `pytest.approx` or `np.testing.assert_allclose`. Set a tolerance that excludes the likely wrong result.
5. For optional imports of `hypothesis` or `mors`, call `pytest.importorskip` with the package name at module level before the import.

For a new physics source, add its test path to `PHYSICS_SOURCES` in `tools/check_test_quality.py`. Mark tests of physical bounds, conservation laws or trends with `physics_invariant`. Include a `reference_pinned` test against a published value, an analytical limit or an independent calculation. Describe the reference and tolerance on a [Validation page](../Validation/phys.md).

## Local checks before opening a PR

The pull request workflow runs the first two commands. The structure check rejects absent or conflicting tiers. It warns about missing source files and unfamiliar root tests. The quality check rejects increases in the count for any rule.

```bash
bash tools/validate_test_structure.sh
python tools/check_test_quality.py --check
```

Run the optional marker reports and Ruff separately.

```bash
python tools/check_test_quality.py --physics-invariant-status
python tools/check_test_quality.py --reference-pinned-status
ruff check src/ tests/
ruff format --check src/ tests/
```
