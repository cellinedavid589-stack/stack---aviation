"""Package current MATLAB sources and short server examples (no result caches).

Run from any directory: python server_timing/build_bundle.py
Uses Python standard library. The ZIP opens directly as a MATLAB project root.
"""
from pathlib import Path
import hashlib
import json
import zipfile

root = Path(__file__).resolve().parent.parent
folders = ["", "pemfc_potential", "thermal_shared_mean3",
           "thermal_reference_stage3", "thermal_reduction_stage4"]
files = [p for folder in folders for p in (root / folder).glob("*.m")]
files += [p for p in (root / "server_timing").iterdir()
          if p.suffix in {".sbatch", ".py", ".md", ".m"}]
files += [root / "server_timing/fixtures/ccl_forcing_short.mat"]
files += [root / "compressorModelData.mat"]  # dependency of inactive compressor branch
files += [root / "human read/49_服务器短算例_飞行与Pt衰退计时_20261210.md"]
files = sorted(set(files))
for p in files:
    if not p.is_file():
        raise FileNotFoundError(p)
out = root / "server_timing/aviation_timing_bundle.zip"
manifest = []
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as archive:
    for p in files:
        data = p.read_bytes()
        name = p.relative_to(root).as_posix()
        archive.writestr(name, data)
        manifest.append({"file": name, "bytes": len(data),
                         "sha256": hashlib.sha256(data).hexdigest()})
    archive.writestr("server_timing/bundle_manifest.json",
                     json.dumps(manifest, ensure_ascii=False, indent=2))
print(f"Packaged {len(files)} files, {out.stat().st_size} bytes: {out}")
