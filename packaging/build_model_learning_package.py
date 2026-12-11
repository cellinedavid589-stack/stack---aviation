"""Curate a standalone learning snapshot. No original model is modified.

prepare: consume frozen source/dependency report and create new package.
finalize: add completed isolated verification and produce ZIP + SHA256.
Existing work products are retained; no recursive deletion is used.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import csv
import difflib
import hashlib
import io
import json
import os
import re
import shutil
import zipfile
from urllib.parse import unquote

ROOT=Path(__file__).resolve().parent.parent
WORK=ROOT/'packaging/work_20261211'
SNAP=WORK/'source_snapshot'
NAME='PEMFC_learning_20261211'
OUT=ROOT/'deliverables'/NAME
TEMPLATES=ROOT/'packaging/templates'
source_map=[]
mapping={}
missing=[]

def sha(data): return hashlib.sha256(data).hexdigest()
def put(rel,data):
    dest=OUT/rel
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_bytes(data if isinstance(data,bytes) else data.encode('utf-8'))

def copy(src,rel,category,original=None):
    data=src.read_bytes(); put(rel,data)
    original=original or src
    key=str(original.resolve()).replace('\\','/').casefold()
    mapping[key]=rel
    source_map.append({'package_path':rel,'original_path':str(original),
                       'original_sha256':sha(data),'category':category,'transformation':'none'})

def note_status(name):
    prefix=name[:2]
    if prefix in {'61','62'}: return '历史证据；其“当前”指写作当时。现有工况已设为空气计量比 1.6，NTNP 已有完整 1200 s 结果。以包内 00 为现状入口。'
    if prefix=='63': return '独立候选计时；未并入本包生产代码。单独 Output_V 加速不等于整段飞行实测加速。'
    if prefix=='64': return '开发中候选；水模型并行/热启动迁移尚未成为本包核心实现。'
    if prefix in {'01','32','33','38','50','55'}: return '需求或设计过程记录；已实现部分请结合后续实施文档和冻结源码确认，未实现设想不得视为已确认模型。'
    return '选录的原始技术记录；旧参数、路径和当时的结论保留作追溯。当前状态及阅读顺序见包内 00。'

LINK=re.compile(r'(!?\[[^\]\n]*\]\()(?P<target><[^>\n]+>|[^)\n]+)(\))')
def rewrite_links(text,original,newrel):
    # Operate only outside fenced blocks and inline code; never change equations.
    fenced=False; output=[]
    for line in text.splitlines(keepends=True):
        if line.lstrip().startswith(('```','~~~')): fenced=not fenced; output.append(line); continue
        if fenced: output.append(line); continue
        def repl(m):
            if line[:m.start()].count('`')%2: return m.group(0)
            raw=m.group('target').strip(); target=raw[1:-1] if raw.startswith('<') else raw
            target=unquote(target)
            if re.match(r'^(https?://|mailto:|data:|#)',target,re.I): return m.group(0)
            # Markdown title syntax is not used in these selected project notes.
            filepart,sep,anchor=target.partition('#')
            filepart=re.sub(r':\d+$','',filepart).replace('\\','/')
            if re.match(r'^/[A-Za-z]:/',filepart): filepart=filepart[1:]
            path=Path(filepart)
            if not path.is_absolute(): path=original.parent/path
            key=str(path.resolve()).replace('\\','/').casefold()
            dest=mapping.get(key)
            if dest:
                relative=os.path.relpath(OUT/dest,(OUT/newrel).parent).replace('\\','/')
                return m.group(1)+'<'+relative+(sep+anchor if sep else '')+'>'+m.group(3)
            missing.append({'source_note':newrel,'target_original':target,'resolved_original':str(path.resolve())})
            n=len(missing)
            relative=os.path.relpath(OUT/'human read/未收录引用.md',(OUT/newrel).parent).replace('\\','/')
            # A missing historic image becomes a link, not a broken image.
            start=m.group(1).lstrip('!')
            return start+'<'+relative+f'#missing-{n}>'+m.group(3)
        output.append(LINK.sub(repl,line))
    return ''.join(output)

def audit_links():
    failures=[]; checked=0
    for p in OUT.rglob('*.md'):
        fenced=False
        for number,line in enumerate(p.read_text(encoding='utf-8-sig').splitlines(),1):
            if line.lstrip().startswith(('```','~~~')): fenced=not fenced; continue
            if fenced: continue
            for m in LINK.finditer(line):
                if line[:m.start()].count('`')%2: continue
                t=m.group('target').strip().strip('<>')
                if re.match(r'^(https?://|mailto:|data:|#)',t,re.I): continue
                path=(p.parent/unquote(t.split('#')[0])).resolve(); checked+=1
                if not path.is_file(): failures.append({'file':str(p.relative_to(OUT)),'line':number,'target':t})
    if failures: raise RuntimeError(json.dumps(failures,ensure_ascii=False,indent=2))
    return {'local_file_links_checked':checked,'missing_local_files':0,
            'scope':'Markdown links outside code; web availability and heading anchors not tested'}

def prepare():
    OUT.mkdir(parents=True,exist_ok=False)
    dependency=json.loads((WORK/'dependencies.json').read_text(encoding='utf-8'))
    assert not dependency['external_files']
    frozen=json.loads((WORK/'snapshot_manifest.json').read_text(encoding='utf-8'))
    frozen_map={f['path']:f for f in frozen['files']}
    selected=sorted(set(dependency['project_files'])|{'compressorModelData_portable.mat','compressorData.mat'})
    for rel in selected:
        assert sha((SNAP/rel).read_bytes())==frozen_map[rel]['sha256']
        copy(SNAP/rel,'model/'+rel,'frozen_current_source',ROOT/rel)
    for name in ['openloop_ccl_array.sbatch']:
        copy(ROOT/'openloop'/name,'model/openloop/'+name,'deployment_reference')
    copy(ROOT/'AGENTS.md','project_conventions_original.md','original_project_conventions')
    copy(WORK/'dependencies.json','provenance/dependencies.json','dependency_analysis')
    copy(WORK/'snapshot_manifest.json','provenance/snapshot_manifest.json','snapshot_provenance')
    # Freeze only completed evidence; exclude all large MAT/checkpoint/source_used trees.
    groups={
      'NTNP_air14_206s':'combined_NTNP_240_20261211_threads4',
      'NTNP_air16_240s':'combined_NTNP_240_20261211_air16_continued',
      'NTNP_air16_1200s':'full1200_air16_20261211_040016_289/NTNP',
      'water_warm_candidate':'warm_start_600s_20261211',
      'legacy_oxygen':'legacy_oxygen_audit_20261211'}
    whitelist={'summary.json','history.csv','oxygen_ceiling.csv','review_metrics.json','review_curves.png',
      'source_manifest.csv','restart_comparison.json','audit.json','legacy_all_cell_profile.csv',
      'legacy_coupled_oxygen_summary.csv','legacy_air_oxygen_spatial.png','timings.csv','comparisons.csv',
      'verification.json','preparation.json','original_source_manifest.csv'}
    for dest,src in groups.items():
        directory=ROOT/'calibration_results'/src
        assert directory.is_dir()
        for f in sorted(directory.iterdir()):
            if f.name in whitelist: copy(f,f'evidence/{dest}/{f.name}','existing_evidence')
    for f in sorted((ROOT/'ref pdf').iterdir()):
        if f.is_file() and not f.name.startswith('Xu'):
            copy(f,'references/'+f.name,'user_supplied_reference')
    review=Path('C:/Users/jialin yang/Downloads/PEMFC_稳态气道与MEA_文献审查_20261211.md')
    copy(review,'references/'+review.name,'user_supplied_literature_review')
    # Images embedded by selected historic notes are retained if individually small.
    prefixes={'01','05','15','16','20','26','32','33','34','35','38','39','50','51','54','55','59','61','62','63','64'}
    notes=[p for p in sorted((ROOT/'human read').glob('*.md')) if p.name[:2] in prefixes or p.name.startswith('23_独立单堆')]
    for p in notes:
        rel='human read/原始说明/'+p.name
        mapping[str(p.resolve()).replace('\\','/').casefold()]=rel
        raw=p.read_text(encoding='utf-8-sig')
        for match in re.finditer(r'!\[[^\]]*\]\(<?([^)>]+)>?\)',raw):
            target=unquote(match.group(1)).split('#')[0].replace('\\','/')
            if re.match(r'^https?://',target): continue
            q=(p.parent/target).resolve()
            if q.is_file() and q.suffix.lower() in {'.png','.jpg','.jpeg','.svg'} and q.stat().st_size<5_000_000:
                key=str(q).replace('\\','/').casefold()
                if key not in mapping:
                    copy(q,'human read/assets/'+sha(q.read_bytes())[:12]+q.suffix,'historic_note_image')
    for p in notes:
        rel='human read/原始说明/'+p.name
        raw=p.read_bytes()
        text=rewrite_links(raw.decode('utf-8-sig'),p,rel)
        put(rel,'> 打包说明（2026-12-11）：'+note_status(p.name)+'\n\n'+text)
        source_map.append({'package_path':rel,'original_path':str(p),'original_sha256':sha(raw),
                           'category':'historic_model_note','transformation':'status_banner_and_local_link_relocation'})
    # Preserve review text but relocate its local references if any.
    rel='references/'+review.name
    put(rel,rewrite_links(review.read_text(encoding='utf-8-sig'),review,rel))
    for row in source_map:
        if row['package_path']==rel: row['transformation']='local_link_relocation_if_present'
    missing_doc='# 未收录的原始引用\n\n这些引用来自历史说明。为避免把大量旧实验快照重新带入学习包，此处保留原路径；它们不是本包的运行依赖。未重新核验的参考资料也列在这里。\n\n'
    for i,m in enumerate(missing,1):
        missing_doc+=f'<a id="missing-{i}"></a>\n\n## {i}\n\n来源：`{m["source_note"]}`\n\n原链接：`{m["target_original"]}`\n\n解析位置：`{m["resolved_original"]}`\n\n'
    put('human read/未收录引用.md',missing_doc)
    for p in TEMPLATES.rglob('*'):
        if p.is_file():
            rel=p.relative_to(TEMPLATES).as_posix(); put(rel,p.read_bytes())
    # Static inventory includes callable signature plus header; not an inferred physical proof.
    rows=[]
    for rel in selected:
        if not rel.endswith('.m'): continue
        lines=(SNAP/rel).read_text(encoding='utf-8-sig',errors='replace').splitlines()
        signature=[]
        for line in lines:
            if not signature and not line.strip().startswith('function'): continue
            signature.append(line.strip())
            if not line.rstrip().endswith('...'): break
        desc=next((l.lstrip('% ').strip() for l in lines if l.startswith('%')),'')
        rows.append({'file':'model/'+rel,'signature':' '.join(signature),'header_summary':desc})
    buf=io.StringIO(newline=''); writer=csv.DictWriter(buf,fieldnames=['file','signature','header_summary']); writer.writeheader(); writer.writerows(rows)
    put('source_inventory.csv','\ufeff'+buf.getvalue())
    index='# 全部 MATLAB 文件索引\n\n共 '+str(len(rows))+' 个原样源码文件；以下为静态提取的签名和文件头，不代替代码审阅。`legacy`、`reference` 名称不代表可随意删除，部分为当前调用依赖。\n\n'
    for row in rows:
        rel=row['file']; index+=f'### [{rel}](<../{rel}>)\n\n`{row["signature"]}`\n\n{row["header_summary"]}\n\n'
    put('human read/05_全部源码索引.md',index)
    # Linkable convention copy is archival text, not an active AGENTS.md.
    rel='project_conventions_original.md'
    put(rel,rewrite_links((ROOT/'AGENTS.md').read_text(encoding='utf-8-sig'),ROOT/'AGENTS.md',rel))
    # Manifest/source link above may add one missing reference; selected 01 is included.
    (WORK/'learning_source_map.json').write_text(json.dumps(source_map,ensure_ascii=False,indent=2),encoding='utf-8')
    compare_evidence(selected)
    finish(False)

def compare_evidence(selected):
    manifest=OUT/'evidence/NTNP_air16_1200s/source_manifest.csv'
    with manifest.open(encoding='utf-8-sig',newline='') as f: refs={r['Name'].replace('\\','/'):r for r in csv.DictReader(f)}
    matched=[]; different=[]; unlisted=[]
    for rel in selected:
        if not rel.endswith('.m'): continue
        if rel not in refs: unlisted.append(rel)
        elif sha((SNAP/rel).read_bytes())==refs[rel]['SHA256'].lower(): matched.append(rel)
        else: different.append(rel)
    with (OUT/'evidence/NTNP_air16_1200s/history.csv').open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    times=[float(r['t_s']) for r in rows]
    assert times==list(range(1201))
    data={'matched_files':matched,'different_files':different,'not_in_evidence_manifest':unlisted,
          'history_rows':len(rows),'history_time_grid_0_to_1200_s':True,
          'scope':'Per-file source comparison; complete-run evidence is reused, not rerun during packaging. Peripheral calibration files were not in the original core manifest.'}
    put('provenance/complete_flight_source_comparison.json',json.dumps(data,ensure_ascii=False,indent=2))
    print(json.dumps({'evidence_source_matches':len(matched),'different':different,'unlisted':unlisted},ensure_ascii=False))

def finish(require_verification):
    if require_verification:
        for name in ['verification.json','isolated_dependencies.json']:
            p=WORK/name; assert p.is_file(),p
            put('provenance/'+name,p.read_bytes())
        check=json.loads((WORK/'verification.json').read_text(encoding='utf-8'))
        assert check['completed'] and check['flight']['valid']
        dep=json.loads((WORK/'isolated_dependencies.json').read_text(encoding='utf-8'))
        assert not dep['external_files']
        put('provenance/verification_run.log',(WORK/'isolated_examples.log').read_bytes())
        # Only documentation changes after executable verification. Model and
        # MATLAB wrappers must still match the precheck ZIP in the final audit.
        for p in TEMPLATES.rglob('*.md'): put(p.relative_to(TEMPLATES).as_posix(),p.read_bytes())
        doc=OUT/'human read/03_算例与验证边界.md'
        details='验证在独立解压副本、MATLAB '+check['matlab_release']+'、`-singleCompThread` 下实际运行完成。\n\n'
        details+='| 算例 | 实测墙钟 s | 记录 |\n|---|---:|---|\n'
        labels={'water':'单片水','potential':'局部电势','pt_interface':'Pt 层接口','flow':'单堆流量','thermal':'两片热模型','flight':'350 片 1 s 飞行'}
        for key,label in labels.items():
            note='现有断言完成' if key=='pt_interface' else '数值输出已记录'
            if key=='flight': note='0、1 s 两个输出点；有效性检查通过'
            details+=f'| {label} | {check[key]["elapsed_s"]:.3f} | {note} |\n'
        details+='\n[完整实测 JSON](<../provenance/verification.json>)；[运行日志](<../provenance/verification_run.log>)；[解压副本依赖检查](<../provenance/isolated_dependencies.json>)。依赖扫描仍为 184 个包内文件、0 个包外项目文件。\n'
        details+=f'\n独立水残差 {check["water"]["scaled_residual_inf"]:.4g}，全单片水差额 {check["water"]["water_balance_mol_s"]:.4g} mol/s；两片热模型区间能量差额 {check["thermal"]["interval_residual_stack_J"]:.4g} J。它们是本次算例的记录值，不是新设的物理验收标准。\n'
        doc.write_text(doc.read_text(encoding='utf-8').replace('<!-- VERIFIED_RESULTS -->',details),encoding='utf-8')
        frozen=json.loads((WORK/'snapshot_manifest.json').read_text(encoding='utf-8'))
        changed=[]; known={r['path'] for r in frozen['files']}
        for item in frozen['files']:
            live=ROOT/item['path']
            digest=sha(live.read_bytes()) if live.is_file() else None
            if digest!=item['sha256']:
                changed.append({'path':item['path'],'frozen_sha256':item['sha256'],'live_sha256':digest})
                if live.is_file() and live.suffix=='.m':
                    diff='\n'.join(difflib.unified_diff((SNAP/item['path']).read_text(encoding='utf-8-sig').splitlines(),live.read_text(encoding='utf-8-sig').splitlines(),fromfile='frozen/'+item['path'],tofile='live/'+item['path']))+'\n'
                    put('provenance/live_diffs/'+item['path']+'.diff',diff)
        new=sorted(p.relative_to(ROOT).as_posix() for folder in ['', 'pemfc_potential','thermal_shared_mean3','thermal_reference_stage3','thermal_reduction_stage4','calibration'] for p in (ROOT/folder).glob('*.m') if p.relative_to(ROOT).as_posix() not in known)
        put('provenance/live_source_drift.json',json.dumps({'observed_utc':datetime.now(timezone.utc).isoformat(),'snapshot_created_utc':frozen['created_utc'],'changed_since_snapshot':changed,'new_m_files_in_scanned_folders':new,'decision':'Keep the verified immutable learning snapshot; do not merge concurrent source changes.'},ensure_ascii=False,indent=2))
    records=json.loads((WORK/'learning_source_map.json').read_text(encoding='utf-8'))
    for row in records: row['package_sha256']=sha((OUT/row['package_path']).read_bytes())
    buf=io.StringIO(newline=''); w=csv.DictWriter(buf,fieldnames=list(records[0])+['package_sha256'] if 'package_sha256' not in records[0] else list(records[0])); w.writeheader(); w.writerows(records)
    put('source_map.csv','\ufeff'+buf.getvalue())
    if not (OUT/'manifest.json').is_file(): put('manifest.json','{"status":"building"}')
    audit=audit_links()
    put('provenance/markdown_link_audit.json',json.dumps(audit,ensure_ascii=False,indent=2))
    files=[{'path':p.relative_to(OUT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p.read_bytes())}
           for p in sorted(OUT.rglob('*')) if p.is_file() and p.name!='manifest.json']
    manifest={'package':NAME,'created_utc':datetime.now(timezone.utc).isoformat(),
              'purpose':'Curated learning snapshot; no physical model changes; not an original checkpoint resume bundle',
              'verification_complete':require_verification,'manifest_excludes_itself':True,'files':files}
    put('manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2))
    suffix='' if require_verification else '_precheck'
    archive=ROOT/'deliverables'/(NAME+suffix+'.zip')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file(): z.write(p,NAME+'/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z: assert z.testzip() is None
    digest=sha(archive.read_bytes())
    archive.with_suffix('.zip.sha256').write_text(digest+'  '+archive.name+'\n',encoding='ascii')
    print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,'payload_files':len(files)+1,'sha256':digest,'link_audit':audit},ensure_ascii=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('action',choices=['prepare','precheck','finalize']); args=parser.parse_args()
    if args.action=='prepare': prepare()
    else: finish(args.action=='finalize')
