# Version: 1.0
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
    raise ValueError('Available for macOS 15+ on Apple Silicon and Ubuntu 24.04 x86-64.')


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


def _install(path, tag):
    from pymol.plugins import installation
    from pymol.Qt import QtWidgets

    with zipfile.ZipFile(path) as archive:
        for name in archive.namelist():
            if not name.startswith('cndb_viewer/') or '..' in name.split('/') or '\\' in name:
                raise ValueError('Unexpected path inside the CNDB archive.')
        version = archive.read('cndb_viewer/__init__.py').splitlines()[0]
        if version != ('# Version: ' + tag[1:]).encode():
            raise ValueError('The plugin version does not match the release.')

    # Keep upgrades in the same startup directory, even with multiple paths.
    viewer = plugins.plugins.get('cndb_viewer')
    directory = installation.get_default_user_plugin_path()
    if viewer:
        init = Path(viewer.filename)
        if init.name != '__init__.py' or init.parent.name != 'cndb_viewer':
            raise ValueError('A different plugin already uses the name cndb_viewer.')
        directory = init.parent.parent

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
