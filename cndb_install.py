# Version: 1.1
# Author: Vinicius Contessoto
# License: MIT
# URL: https://github.com/contessoto/cndb-viewers
"""Install or update CNDB Trajectory for PyMOL.

Choose Plugin > CNDB Trajectory - Install or Update, then approve the
platform-specific package. Restart PyMOL and use Plugin > CNDB Trajectory
to view CNDB chromatin trajectories and NDB structures. The viewer includes
a native reader. No network requests or downloads occur on startup.
"""

import hashlib
import json
import os
import platform
import re
import sys
import tempfile
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import URLError

from pymol import cmd, plugins

_REPO = 'contessoto/cndb-viewers'
_TITLE = 'CNDB Trajectory'
_MAX_SIZE = 32 * 1024 * 1024


def _platform():
    if sys.version_info < (3, 10):
        raise ValueError('The viewer requires PyMOL with Python 3.10 or newer.')
    cpu = platform.machine().lower()
    if sys.platform == 'darwin' and cpu == 'arm64' and int(platform.mac_ver()[0].split('.')[0]) >= 15:
        return 'macos-arm64'
    if sys.platform == 'linux' and cpu == 'x86_64':
        return 'linux-x86_64'
    if sys.platform == 'win32' and cpu in ('amd64', 'x86_64') and sys.maxsize > 2**32:
        return 'windows-x86_64'
    raise ValueError('Available for Windows x86-64, macOS 15+ on Apple Silicon and Ubuntu 24.04 x86-64.')


def _read(url, limit):
    for attempt in range(2):
        try:
            with urllib.request.urlopen(url, timeout=20) as response:
                data = response.read(limit + 1)
            break
        except (ConnectionError, TimeoutError, URLError) as error:
            if attempt or hasattr(error, 'code'):
                raise
    if len(data) > limit:
        raise ValueError('The download exceeded the expected size.')
    return data


def _latest(filename):
    release = json.loads(_read('https://api.github.com/repos/' + _REPO + '/releases/latest', 1024 * 1024))
    tag = release['tag_name']
    if release['draft'] or release['prerelease'] or not re.fullmatch(r'v[0-9]+\.[0-9]+\.[0-9]+', tag):
        raise ValueError('Expected a stable CNDB release.')
    for asset in release['assets']:
        if asset['name'] == filename and re.fullmatch(r'sha256:[0-9a-f]{64}', asset.get('digest') or ''):
            return tag, asset['digest']
    raise ValueError('No verified release asset for ' + filename)


def _download(tag, filename, digest):
    url = 'https://github.com/{}/releases/download/{}/{}'.format(_REPO, tag, filename)
    data = _read(url, _MAX_SIZE)
    if 'sha256:' + hashlib.sha256(data).hexdigest() != digest:
        raise ValueError('The archive does not match the GitHub release checksum.')
    return data


def _check_package(path, tag):
    """The native installer removes the old package before copying a new one."""
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        if len(names) != len(set(names)):
            raise ValueError('Duplicate paths inside the CNDB archive.')
        for name in names:
            if not name.startswith('cndb_viewer/') or '..' in name.split('/') or '\\' in name:
                raise ValueError('Unexpected path inside the CNDB archive.')
        base = 'cndb_viewer/cndb_viewers/'
        worker = 'bin/cndb-worker.exe' if sys.platform == 'win32' else 'bin/cndb-worker'
        for part in ('__init__.py', 'pm.py', 'reader.py', 'panel.py', worker):
            if base + part not in names or not archive.getinfo(base + part).file_size:
                raise ValueError('Incomplete CNDB package. Missing ' + part)
        entry = archive.read('cndb_viewer/__init__.py')
        if not entry.startswith(('# Version: ' + tag[1:] + '\n').encode()):
            raise ValueError('The plugin version does not match the release.')


def _plugin_directory():
    """Reuse a registered user directory to preserve custom startup preferences."""
    from pymol.plugins import installation

    viewer = plugins.plugins.get('cndb_viewer')
    registered = plugins.get_startup_path(useronly=True)
    if viewer:
        init = Path(viewer.filename)
        if (init.name != '__init__.py' or init.parent.name != 'cndb_viewer'
                or not (init.parent / 'cndb_viewers' / 'pm.py').is_file()):
            raise ValueError('A different plugin already uses the name cndb_viewer.')
        target = init.parent.parent
    else:
        installer = plugins.plugins.get('cndb_install')
        target = Path(installer.filename).parent if installer else None
        if target not in map(Path, registered):
            target = Path(registered[0] if registered else installation.get_default_user_plugin_path())
    # Preserve the spelling of the registered path. PyMOL compares strings.
    directory = next((d for d in registered if Path(d) == target), str(target))
    rc = Path(plugins.PYMOLPLUGINSRC)
    if rc.is_file() and not rc.read_bytes().startswith(b'# AUTOGENERATED FILE'):
        if directory not in registered or not target.is_dir() or not os.access(target, os.W_OK):
            raise ValueError('Select a writable startup directory in Plugin Manager first. '
                             'Your custom PyMOL preferences have been left intact.')
    return directory


def _install(path, tag):
    from pymol.plugins import installation
    from pymol.Qt import QtWidgets

    _check_package(path, tag)
    directory = _plugin_directory()

    # PyMOL 3.1 mimic_tk expects Qt 5 button names even under PyQt6.
    box = QtWidgets.QMessageBox
    missing = [key for key in ('Yes', 'No', 'Ok', 'Cancel', 'Retry', 'NoButton') if not hasattr(box, key)]
    try:
        for key in missing:
            setattr(box, key, getattr(box.StandardButton, key))
        installation.installPluginFromFile(str(path), plugdir=str(directory))
    finally:
        for key in missing:
            delattr(box, key)


def _wait(label, function, *args):
    """Keep Qt responsive. A cancelled request never reaches installation."""
    from pymol.Qt import QtCore, QtWidgets

    dialog = QtWidgets.QProgressDialog(label, 'Cancel', 0, 0)
    dialog.setWindowTitle(_TITLE)
    timer = QtCore.QTimer(dialog)
    pool = ThreadPoolExecutor(max_workers=1)
    try:
        result = pool.submit(function, *args)
        timer.timeout.connect(lambda: result.done() and dialog.accept())
        timer.start(80)
        if not (dialog.exec() if hasattr(dialog, 'exec') else dialog.exec_()):
            return None
        return result.result()
    finally:
        timer.stop()
        timer.timeout.disconnect()
        del dialog  # Release the Qt window before PyMOL can exit.
        pool.shutdown(wait=False)


def cndb_install():
    """
    DESCRIPTION

        Check GitHub for the latest CNDB Trajectory viewer and offer to
        install it through PyMOL's Plugin Manager. Requires the Qt GUI.
        Run again to check for updates. Restart after installation.

    USAGE

        cndb_install
    """
    if not plugins.HAVE_QT:
        print('Start PyMOL with the Qt GUI to install CNDB Trajectory.')
        return

    from pymol.Qt import QtCore, QtWidgets
    from pymol.plugins.installation import cmp_version

    box = QtWidgets.QMessageBox
    app = QtWidgets.QApplication.instance()
    if app is None or QtCore.QThread.currentThread() != app.thread():
        print('Choose Plugin > CNDB Trajectory - Install or Update in the PyMOL window.')
        return

    try:
        if plugins.pref_get('network_access_ok', 0) < 0:
            raise ValueError('Network downloads are disabled in Plugin Manager.')
        target = _platform()
        filename = 'cndb_viewer-' + target + '.zip'
        release = _wait('Checking GitHub for CNDB releases...', _latest, filename)
        if not release:
            return
        tag, digest = release
        viewer = plugins.plugins.get('cndb_viewer')
        if viewer:
            _plugin_directory()
            if not re.fullmatch(r'[0-9]+\.[0-9]+\.[0-9]+', viewer.get_version()):
                raise ValueError('Unrecognized installed CNDB version. Check Plugin Manager.')
        if viewer and cmp_version(viewer.get_version(), tag[1:]) >= 0:
            box.information(None, _TITLE, 'Already up to date ({}).'.format(viewer.get_version()))
            return

        message = ('Download and install CNDB Trajectory {} for {}?\n\n'
                   'Source: https://github.com/{}\n'
                   'Includes Python code and an unsigned native reader. '
                   'Only install software you trust. Restart PyMOL after installation.').format(tag, target, _REPO)
        if target.startswith('linux'):
            message += '\n\nBuilt for Ubuntu 24.04 with HDF5, Tcl 8.6, curl and zlib.'
        buttons = box.StandardButton
        if box.question(None, _TITLE, message, buttons.Yes | buttons.No, buttons.No) != buttons.Yes:
            return
        data = _wait('Downloading and verifying ' + filename, _download, tag, filename, digest)
        if data:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / filename
                path.write_bytes(data)
                _install(path, tag)
    except Exception as exc:
        box.warning(None, _TITLE, 'Could not install CNDB Trajectory.\n{}\n\n'
                    'Manual installation: https://github.com/{}/releases/latest'.format(exc, _REPO))


def __init_plugin__(app=None):
    if plugins.HAVE_QT:
        plugins.addmenuitemqt(_TITLE + ' - Install or Update', cndb_install)


cmd.extend('cndb_install', cndb_install)


def test_cndb_install():
    """Exercise release selection and integrity checks without Qt or network."""
    import io
    from unittest.mock import patch
    import pytest

    name = 'cndb_viewer-linux-x86_64.zip'
    digest = 'sha256:' + hashlib.sha256(b'archive').hexdigest()
    release = dict(tag_name='v1.0.0', draft=False, prerelease=False,
                   assets=[dict(name=name, digest=digest)])

    def metadata(*args, **kwargs):
        return io.BytesIO(json.dumps(release).encode())

    with patch.object(urllib.request, 'urlopen', side_effect=metadata):
        assert _latest(name) == ('v1.0.0', digest)
        with pytest.raises(ValueError):
            _latest('cndb_viewer-macos-arm64.zip')
        release['prerelease'] = True
        with pytest.raises(ValueError):
            _latest(name)
    with patch.object(urllib.request, 'urlopen', return_value=io.BytesIO(b'wrong archive')):
        with pytest.raises(ValueError, match='checksum'):
            _download('v1.0.0', name, digest)


def test_cndb_install_preserves_custom_startup(tmp_path, monkeypatch):
    from types import SimpleNamespace
    import pytest

    rc = tmp_path / 'custom.py'
    rc.write_text('# custom startup\n')
    folder = tmp_path / 'user plugins'
    folder.mkdir()
    installer = SimpleNamespace(filename=str(folder / 'cndb_install.py'))
    paths = [str(tmp_path), str(folder) + '/']
    monkeypatch.setattr(plugins, 'plugins', {'cndb_install': installer})
    monkeypatch.setattr(plugins, 'PYMOLPLUGINSRC', str(rc))
    monkeypatch.setattr(plugins, 'get_startup_path', lambda useronly: paths)
    assert _plugin_directory() == paths[1]
    paths.clear()
    with pytest.raises(ValueError, match='custom PyMOL preferences'):
        _plugin_directory()
    assert rc.read_text() == '# custom startup\n'


def test_cndb_install_rejects_incomplete_zip(tmp_path):
    import pytest

    path = tmp_path / 'broken.zip'
    with zipfile.ZipFile(path, 'w') as archive:
        archive.writestr('cndb_viewer/__init__.py', '# Version: 1.0.0\n')
    with pytest.raises(ValueError, match='Incomplete'):
        _check_package(path, 'v1.0.0')


def test_cndb_install_windows(tmp_path, monkeypatch):
    import pytest

    monkeypatch.setattr(sys, 'platform', 'win32')
    monkeypatch.setattr(platform, 'machine', lambda: 'AMD64')
    monkeypatch.setattr(sys, 'version_info', (3, 12))
    monkeypatch.setattr(sys, 'maxsize', 2**63 - 1)
    assert _platform() == 'windows-x86_64'
    path = tmp_path / 'cndb_viewer-windows-x86_64.zip'
    with zipfile.ZipFile(path, 'w') as archive:
        archive.writestr('cndb_viewer/__init__.py', '# Version: 0.1.3\n')
        for name in ('__init__.py', 'pm.py', 'reader.py', 'panel.py', 'bin/cndb-worker'):
            archive.writestr('cndb_viewer/cndb_viewers/' + name, b'example')
    with pytest.raises(ValueError, match='cndb-worker.exe'):
        _check_package(path, 'v0.1.3')
    with zipfile.ZipFile(path, 'a') as archive:
        archive.writestr('cndb_viewer/cndb_viewers/bin/cndb-worker.exe', b'example')
    _check_package(path, 'v0.1.3')
    monkeypatch.setattr(platform, 'machine', lambda: 'ARM64')
    with pytest.raises(ValueError, match='Available for'):
        _platform()
