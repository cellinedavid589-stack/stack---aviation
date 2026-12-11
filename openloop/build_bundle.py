"""Build a source-only or source+immutable-input ZIP for the Slurm workflow.

python openloop/build_bundle.py [--run-dir PATH] [--output PATH]
Never includes local performance histories, shards, caches or test results.
The source manifest must match the frozen run. Standard library only.
"""
from pathlib import Path
import argparse
import hashlib
import json
import zipfile


def main():
    root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    out = args.output or root / 'openloop/aviation_openloop_bundle.zip'
    folders = ['', 'pemfc_potential', 'thermal_shared_mean3',
               'thermal_reference_stage3', 'thermal_reduction_stage4']
    sources = [p for folder in folders for p in (root / folder).glob('*.m')]
    selected = {p.relative_to(root).as_posix(): p for p in sources}
    for p in (root / 'openloop').iterdir():
        if p.suffix in {'.py', '.sbatch', '.ps1', '.md'}:
            selected[p.relative_to(root).as_posix()] = p
    for name in ['compressorModelData.mat',
                 'human read/50_四工况本地飞行与云端开环衰退_任务方案_20261210.md',
                 'human read/51_开环四工况计算_运行与检查说明_20261210.md']:
        selected[name] = root / name
    if args.run_dir:
        run = args.run_dir.resolve()
        m = json.loads((run / 'run_manifest.json').read_text(encoding='utf-8'))
        if m['test_mode'] or m['duration_s'] != 1200 or m['n_missions'] != 40:
            raise ValueError('Only complete production experiment settings can be packaged.')
        expected = {s['Name']: s['SHA256'] for s in m['source_manifest']}
        actual = {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sources}
        if actual != expected:
            raise ValueError('Current sources differ from the frozen experiment. Use its original source copy.')
        prefix = 'openloop_runs/' + m['run_id'] + '/'
        for name in ['run_manifest.mat', 'run_manifest.json']:
            selected[prefix + name] = run / name
        for case in m['cases']:
            for name in ['forcing.mat', 'input_manifest.mat']:
                relative = 'inputs/' + case['alias'] + '/' + name
                selected[prefix + relative] = run / relative
    for p in selected.values():
        if not p.is_file():
            raise FileNotFoundError(p)
    out.parent.mkdir(parents=True, exist_ok=True)
    records = []
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as archive:
        for name, p in sorted(selected.items()):
            data = p.read_bytes()
            archive.writestr(name, data)
            records.append({'file': name, 'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()})
        archive.writestr('openloop/bundle_manifest.json', json.dumps(records, ensure_ascii=False, indent=2))
    print(f'Packaged {len(records)} files, {out.stat().st_size} bytes: {out}')


if __name__ == '__main__':
    main()
