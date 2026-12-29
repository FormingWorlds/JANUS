"""Protect files in the directory from which a JANUS example starts."""

import runpy
from pathlib import Path
from unittest.mock import Mock

import matplotlib as mpl
import pytest

pytest.importorskip('mors')

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'


@pytest.mark.parametrize('script', ['demo_runaway_greenhouse.py', 'demo_instellation.py'])
@pytest.mark.parametrize('kind', ['empty', 'populated', 'file', 'link', 'dangling'])
def test_example_refuses_existing_output(tmp_path, monkeypatch, script, kind):
    """Refuse an occupied path before any data download or change to the user's files."""
    monkeypatch.chdir(tmp_path)
    output = tmp_path / 'output'
    target = tmp_path / 'results'
    if kind in ('empty', 'populated'):
        output.mkdir()
        if kind == 'populated':
            (output / 'result').write_bytes(b'keep')
    elif kind == 'file':
        output.write_bytes(b'keep')
    else:
        if kind == 'link':
            target.mkdir()
            (target / 'result').write_bytes(b'keep')
        output.symlink_to(target, target_is_directory=True)

    identity = output.lstat().st_ino
    download = Mock(side_effect=AssertionError('unexpected download'))
    monkeypatch.setattr('janus.utils.DownloadSpectralFiles', download)
    monkeypatch.setattr('janus.utils.logs.setup_logger', Mock())
    with mpl.rc_context(), pytest.raises(SystemExit, match='output.*already exists'):
        runpy.run_path(str(EXAMPLES / script), run_name='__main__')

    download.assert_not_called()
    assert output.lstat().st_ino == identity
    if kind in ('link', 'dangling'):
        assert output.readlink() == target
        assert target.exists() == (kind == 'link')
    if kind in ('populated', 'link'):
        assert (output / 'result').read_bytes() == b'keep'
    elif kind == 'file':
        assert output.read_bytes() == b'keep'
    elif kind == 'empty':
        assert not list(output.iterdir())
