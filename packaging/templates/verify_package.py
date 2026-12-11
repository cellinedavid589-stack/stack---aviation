"""Verify every delivered payload byte using Python 3 standard library.

Run: python verify_package.py [package_root]
manifest.json is excluded from its own manifest; the ZIP has a separate SHA256.
"""
import hashlib
import json
from pathlib import Path
import sys

root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
manifest = json.loads((root/'manifest.json').read_text(encoding='utf-8'))
problems = []
for item in manifest['files']:
    path = root/item['path']
    if not path.is_file():
        problems.append('missing: '+item['path']); continue
    data = path.read_bytes()
    if len(data)!=item['bytes'] or hashlib.sha256(data).hexdigest()!=item['sha256']:
        problems.append('changed: '+item['path'])
expected={x['path'] for x in manifest['files']}|{'manifest.json'}
extra=sorted(p.relative_to(root).as_posix() for p in root.rglob('*')
             if p.is_file() and p.relative_to(root).as_posix() not in expected)
print(json.dumps({'verified_files':len(manifest['files']), 'problems':problems,
                  'extra_files':extra, 'passed':not problems}, ensure_ascii=False, indent=2))
sys.exit(1 if problems else 0)
