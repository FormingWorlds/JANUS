# Contributing guidelines

## Development

Start with the [standalone installation](https://proteus-framework.org/JANUS/How-to/installation.html). Use a dedicated Python environment and run the commands below from the repository root.

### Building the documentation

Edit the [Markdown sources](https://github.com/FormingWorlds/JANUS/tree/main/docs). Add new pages under `nav` in [mkdocs.yml](https://github.com/FormingWorlds/JANUS/blob/main/mkdocs.yml).

```bash
python -m pip install -e ".[docs]"
zensical build --clean
zensical serve
```

Open the address in the terminal. Check the rendered page against the [published JANUS documentation](https://proteus-framework.org/JANUS/).

### Running tests

Install the `develop` extra and set `RAD_DIR` to the absolute path of a compiled SOCRATES tree before you collect tests. Follow the [test guide](https://proteus-framework.org/JANUS/How-to/test.html) for the Oak spectral data, the pull request selection and coverage. A bare pytest run also selects the integration tests.

Run the structural and test quality checks that the pull request workflow requires.

```bash
bash tools/validate_test_structure.sh
python tools/check_test_quality.py --check
```

Check the Python style locally. Keep unrelated formatting changes out of your contribution.

```bash
ruff check src/ tests/
ruff format --check src/ tests/
```

### Making a release

JANUS uses [calendar versions](https://calver.org/) with an optional patch number.

1. Preview the next release in a clean checkout.

    ```bash
    bump-my-version bump release --dry-run --verbose
    ```

2. Use the `release` part for a new date or `patch` for another release on the same date. Apply the chosen change without the dry run option.
3. Check both version fields in `pyproject.toml`. Update `__version__` in `src/janus/__init__.py` and the version and release date in `CITATION.cff` separately.
4. Commit the matching versions and submit the changes for review.
5. After the merge, create a [GitHub release](https://github.com/FormingWorlds/JANUS/releases) with the same version as the tag.

Publication of the release starts the [PyPI workflow](https://github.com/FormingWorlds/JANUS/actions/workflows/publish.yaml). It builds [fwl-janus](https://pypi.org/project/fwl-janus/) from the project metadata. It does not read `requirements.txt` or `requirements_full.txt`.
