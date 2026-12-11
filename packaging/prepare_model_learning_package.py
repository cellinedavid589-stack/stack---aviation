"""Freeze only current source candidates for a read-only learning export.

This script creates a new work directory and refuses to overwrite an existing
snapshot. It never edits or removes project sources or experiment results.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import shutil

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / 'packaging/work_20261211'
SNAPSHOT = WORK / 'source_snapshot'
FOLDERS = ['', 'pemfc_potential', 'thermal_shared_mean3',
           'thermal_reference_stage3', 'thermal_reduction_stage4', 'calibration']

def sha(data):
    return hashlib.sha256(data).hexdigest()

def main():
    SNAPSHOT.mkdir(parents=True, exist_ok=False)
    records = []
    for folder in FOLDERS:
        for path in sorted((ROOT / folder).glob('*.m')):
            relative = path.relative_to(ROOT)
            data = path.read_bytes()
            dest = SNAPSHOT / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            records.append({'path': relative.as_posix(), 'bytes': len(data),
                            'sha256': sha(data), 'source_mtime_ns': path.stat().st_mtime_ns})
    for name in ['compressorModelData.mat', 'compressorModelData_portable.mat', 'compressorData.mat']:
        path = ROOT / name
        shutil.copy2(path, SNAPSHOT / name)
        data = path.read_bytes()
        records.append({'path': name, 'bytes': len(data), 'sha256': sha(data),
                        'source_mtime_ns': path.stat().st_mtime_ns})
    changed = [r['path'] for r in records
               if sha((ROOT / r['path']).read_bytes()) != r['sha256']]
    report = {'created_utc': datetime.now(timezone.utc).isoformat(),
              'source_root': str(ROOT), 'snapshot_root': str(SNAPSHOT),
              'changed_during_copy': changed, 'files': records}
    (WORK / 'snapshot_manifest.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    if changed:
        raise RuntimeError('Source changed during snapshot; inspect manifest before continuing.')
    print(json.dumps({'snapshot': str(SNAPSHOT), 'files': len(records), 'stable': True}, ensure_ascii=False))

if __name__ == '__main__':
    main()
