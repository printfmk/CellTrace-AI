"""Compose a fresh Windows test tree from this checkout and the pinned portable release."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
PIN = json.loads((ROOT / 'tools/release.json').read_text('utf8'))


def checksum(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def build(archive, target):
    if checksum(archive) != PIN['sha256']:
        raise ValueError('Wrong ZIP or checksum mismatch. Use ' + PIN['file'])
    target.mkdir(parents=True, exist_ok=False)
    with ZipFile(archive) as release:
        release.extractall(target)
    app = target / 'CellTrace_AI'
    # Only explicitly listed application files are included. Keep local reports out.
    for key in PIN['sources']:
        if key.startswith('browser/engine/'):
            continue
        dest = app / key
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes((ROOT / key).read_bytes())
    with ZipFile(app / 'browser/engine.zip', 'w', ZIP_DEFLATED) as engine:
        for key in PIN['sources']:
            if key.startswith('browser/engine/'):
                engine.write(ROOT / key, key.removeprefix('browser/engine/'))
    manifest = app / 'manifest.json'
    files = {p.relative_to(app).as_posix(): checksum(p) for p in sorted(app.rglob('*'))
             if p.is_file() and p != manifest}
    manifest.write_text(json.dumps(files, indent=2, ensure_ascii=False), 'utf8')
    print('Ready:', app)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('target', type=Path, help='A new, empty build location')
    opt = parser.parse_args()
    build(opt.archive, opt.target)
