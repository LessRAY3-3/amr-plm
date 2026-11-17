"""Recovered archive checks reject corrupted data and historical sidecars."""
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
import proteingym_tail_recovery_audit as mod  # noqa: E402


def archive_fixture(path, corruption=None):
    data = b'mutant,score\nexample,1\n'
    digest = hashlib.sha256(data).hexdigest()
    record = {'bytes':len(data), 'sha256':digest,
              'sidecars':{'historical.sha256':digest + '  example.csv\n'}}
    if corruption == 'digest':
        record['sha256'] = '0' * 64
    if corruption == 'sidecar':
        record['sidecars']['historical.sha256'] = '0' * 64 + '  example.csv\n'
    manifest = json.dumps({'members':{'example.csv':record}}).encode()
    with tarfile.open(path, 'w') as archive:
        items = [('example.csv', data), ('source_manifest.json', manifest)]
        if corruption == 'duplicate':
            items.append(('example.csv', data))
        for name, content in items:
            info = tarfile.TarInfo(name)
            info.size = len(content)
            archive.addfile(info, io.BytesIO(content))
    return data


def test_verified_bytes_returned_without_extraction(tmp_path):
    path = tmp_path / 'input.tar'
    data = archive_fixture(path)
    assert mod.members(path) == {'example.csv':data}
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize('corruption,reason', [
    ('digest', 'checksum'), ('sidecar', 'sidecar'), ('duplicate', 'duplicate')])
def test_archive_corruption_rejected(tmp_path, corruption, reason):
    path = tmp_path / 'input.tar'
    archive_fixture(path, corruption)
    with pytest.raises(ValueError, match=reason):
        mod.members(path)
