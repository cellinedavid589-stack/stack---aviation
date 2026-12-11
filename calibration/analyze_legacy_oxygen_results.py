"""Read-only audit of supplied legacy MAT/CSV results; never runs old models.

Run with Python (numpy, pandas, h5py, matplotlib). Input files remain in the
user-specified tFNM project. Derived evidence is saved in the current project.
MAT v7.3 numeric axes are transposed to MATLAB's time x cell convention.
"""
from pathlib import Path
import json
import hashlib
import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OLD = Path('E:/DeskTop/主要科研/tFNM/stack - aviation')
OUT = ROOT / 'calibration_results/legacy_oxygen_audit_20261211'
OUT.mkdir(parents=True, exist_ok=True)


def numeric(file, path):
    values = np.asarray(file[path][()])
    if h5py.check_dtype(ref=values.dtype) is not None:
        # MATLAB struct arrays store their scalar fields as HDF5 references.
        values = np.array([np.asarray(file.file[r][()]).item()
                           for r in values.ravel()]).reshape(values.shape)
    return values.T


def scalar(file, path):
    return float(numeric(file, path).ravel()[0])


def text(file, path):
    return ''.join(map(chr, np.asarray(file[path][()]).ravel()))


def psat(T):
    t = T-273.15
    return 101325*10**(1.4454e-7*t**3-9.1837e-5*t*t+.02953*t-2.1794)


def locate(a, times, ids):
    r, c = np.unravel_index(np.argmin(a), a.shape)
    return {'value': float(a[r,c]), 't_s': float(times[r]), 'cell_id': int(ids[c])}


profiles = []
snapshots = []
source_records = []
files = sorted((OLD/'aviation_profile_results').glob('*.mat'))
files += sorted((OLD/'aviation_profile_results/high_temperature_low_pressure').glob('*.mat'))
for path in files:
    print('Reading',path.name,flush=True)
    with h5py.File(path, 'r') as f:
        t = numeric(f,'hist/t').ravel()
        q = numeric(f,'hist/air/Q_entry')
        temp = numeric(f,'hist/T_mea')
        v = numeric(f,'hist/V')
        ids = numeric(f,'hist/ccl/cell_ids').ravel().astype(int) if 'hist/ccl/cell_ids' in f else np.array([int(scalar(f,'cfg/ccl_cell_id'))])
        po2 = numeric(f,'hist/ccl/pO2_ccl_Pa')
        co2 = numeric(f,'hist/ccl/C_O2_ccl_mol_m3')
        tccl = numeric(f,'hist/ccl/T_ccl_K')
        saturation = numeric(f,'hist/ccl/s_ccl')
        min_st = numeric(f,'hist/metrics/min_Stoich_air').ravel()
        current = numeric(f,'hist/metrics/I_cell_A').ravel()
        pin = numeric(f,'hist/boundary/air/inlet_pressure_Pa').ravel()
        inlet_flow = numeric(f,'hist/boundary/air/actual_inlet_mass_flow_kg_s').ravel()
        rh = scalar(f,'cfg/RH_cathode')
        # Reproduce the old adapter's composition convention, including its
        # use of mean MEA temperature instead of inlet gas temperature.
        yvap = np.clip(rh*psat(temp.mean(axis=1))/pin,0,.95)
        mass_o = .21*(1-yvap)*32
        Y = mass_o/(mass_o+.79*(1-yvap)*28.02+yvap*18.02)
        consume = current*.032/(4*96485.3383)
        st = q*Y[:,None]/consume[:,None]
        # Independent algebraic reconstruction from the SAVED minimum ratio.
        st_from_min = q*(min_st/q.min(axis=1))[:,None]
        assert np.array_equal(t,np.arange(1201)), path
        assert q.shape == temp.shape == v.shape == (1201,350)
        assert po2.shape == co2.shape == (1201,len(ids))
        assert len(ids)==len(set(ids)) and np.all((ids>=1)&(ids<=350))
        assert all(np.all(np.isfinite(a)) for a in [q,temp,v,po2,co2,st])
        # Old CCL mean is (C_node3+C_node4)/2; old CL half-generation
        # gradient gives C_node4 = mean - j L_CL/(16 F D_eff_CL).
        Aact = scalar(f,'state/air/net/A_act') if 'state/air/net/A_act' in f else .034925
        j = current/Aact
        diffusivity = 2.652e-5*(temp[:,ids-1]/333.15)**1.5
        effective = diffusivity*(.3*(1-saturation))**2.5
        c_mem_rebuilt = co2-j[:,None]*1e-5/(16*96487*effective)
        flags = {'diagnostic_steps':0,'step_invalid':0,'corrector_not_converged':0,'corrector_hard_invalid':0}
        invalid_steps = []
        for step,ref in enumerate(f['hist/diagnostics_step'][()].ravel(),1):
            d=f[ref]; flags['diagnostic_steps']+=1
            flags['step_invalid']+=int(not scalar(d,'valid'))
            name='output_v_correct' if 'output_v_correct' in d else 'output_v'
            flags['corrector_not_converged']+=int(not scalar(d,name+'/fully_converged'))
            flags['corrector_hard_invalid']+=int(not scalar(d,name+'/hard_valid'))
            if not scalar(d,'valid'):
                invalid_steps.append({'t_s':float(t[step]), 'invalid_components':[
                    key for key,group in d.items()
                    if isinstance(group,h5py.Group) and 'valid' in group
                    and not scalar(group,'valid')]})
        record={'file':str(path),'file_bytes':path.stat().st_size,
                'RH_cathode':rh,'target_stoich_air':scalar(f,'cfg/stoich_air'),
                'coolant_L_min':scalar(f,'cfg/Q_coolant_L_min'),
                'T_coolant_K':scalar(f,'cfg/T_coolant_in_K'),
                'thermal_model':text(f,'cfg/thermal_model'),
                'ccl_cells':ids.tolist(),'n_cell_time_samples':int(q.size),
                'n_ccl_time_samples':int(po2.size),'minimum_air_stoich':locate(st,t,np.arange(1,351)),
                'min_saved_stoich':float(min_st.min()),
                'stoich_rebuild_max_error':float(np.max(np.abs(st-st_from_min))),
                'last_mapping_stoich_max_error':float(np.max(np.abs(st[-1]-numeric(f,'state/mapping/air/Stoich').ravel()))),
                'stoich_below_one_count':int((st<1).sum()),'nonpositive_flow_count':int((q<=0).sum()),
                'minimum_pO2_ccl_Pa':locate(po2,t,ids),'nonpositive_pO2_count':int((po2<=0).sum()),
                'minimum_C_O2_ccl':locate(co2,t,ids),
                'minimum_C_O2_membrane_rebuilt':locate(c_mem_rebuilt,t,ids),
                'pO2_RT_consistency_max_Pa':float(np.max(np.abs(po2-co2*8.314*tccl))),
                'minimum_voltage':locate(v,t,np.arange(1,351)),
                'sum_entry_over_total_inlet_range':[float((q.sum(axis=1)/inlet_flow).min()),float((q.sum(axis=1)/inlet_flow).max())],
                'maximum_rear_flow_deficit_from_mean':float((1-q[:,-1]/q.mean(axis=1)).max()),
                'state_cumulative_valid':bool(scalar(f,'state/diagnostics/valid')),
                'flags':flags,'invalid_steps':invalid_steps}
        profiles.append(record)
        for time in [0,180,199,202,210,239,240,600,960,1200]:
            for cell in [1,175,334,340,341,347,350]:
                c=cell-1
                row={'source_file':path.name,'t_s':time,'cell_id':cell,
                     'air_entry_kg_s':q[time,c],'air_stoich_rebuilt':st[time,c],
                     'air_flow_over_mean':q[time,c]/q[time].mean(),
                     'T_mea_K':temp[time,c],'V_cell_V':v[time,c]}
                hit=np.flatnonzero(ids==cell)
                row['pO2_ccl_Pa']=float(po2[time,hit[0]]) if len(hit) else np.nan
                snapshots.append(row)
        if len(ids)==350:
            pd.DataFrame({'cell_id':ids,'flow_202_kg_s':q[202], 'stoich_202':st[202],
                          'pO2_202_Pa':po2[202],'pO2_min_Pa':po2.min(axis=0),
                          'stoich_min':st.min(axis=0),'flow_210_kg_s':q[210],
                          'stoich_210':st[210],'pO2_210_Pa':po2[210]}).to_csv(OUT/'legacy_all_cell_profile.csv',index=False)

extract=OLD/'coupled_runs/analysis_extract_20260908_181132'
phase=pd.read_csv(extract/'condition_coupling_phase_cell.csv')
stack=pd.read_csv(extract/'condition_coupling_stack_time.csv')
summ=pd.read_csv(extract/'condition_coupling_summary.csv')
keys=['run_id','coupling_point_mission','flight_phase','cell_id']
assert not phase.duplicated(keys).any()
assert not stack.duplicated(['run_id','coupling_point_mission','t_s']).any()
assert phase[['pO2_ccl_min_Pa','V_cell_min_V']].notna().all().all()
condition=[]
for name,g in phase.groupby('operating_condition_id'):
    assert set(g.coupling_point_mission)=={0,10,20,30,40}
    for (_,mission),cg in g.groupby(['run_id','coupling_point_mission']):
        assert set(cg.cell_id)==set(range(1,351)) and len(cg)==1750
        assert np.all(cg.groupby('cell_id').n_samples.sum().to_numpy()==1201)
    rows=stack[stack.operating_condition_id==name]
    assert len(rows)==6005 and set(rows.t_s)==set(range(1201))
    worst=g.loc[g.pO2_ccl_min_Pa.idxmin()]
    bol=g[g.coupling_point_mission==0]
    record={'condition':name,'coupling_points':5,'phase_cell_rows':len(g),
            'pO2_BOL_min_Pa':bol.pO2_ccl_min_Pa.min(),'pO2_all_points_min_Pa':worst.pO2_ccl_min_Pa,
            'worst_cell_id':int(worst.cell_id),'worst_mission':int(worst.coupling_point_mission),
            'worst_phase':worst.flight_phase,'nonpositive_pO2_minima':int((g.pO2_ccl_min_Pa<=0).sum()),
            'minimum_voltage_V':g.V_cell_min_V.min(),
            'RH':float(rows.RH_in_air_frac.iloc[0]),'target_stoich':float(rows.stoich_air_target.iloc[0]),
            'coolant_L_min':float(rows.Q_coolant_L_min.iloc[0])}
    expected=summ[summ.operating_condition_id==name].min_pO2_ccl_Pa.min()
    assert np.isclose(record['pO2_all_points_min_Pa'],expected,rtol=0,atol=1e-8)
    condition.append(record)
pd.DataFrame(condition).to_csv(OUT/'legacy_coupled_oxygen_summary.csv',index=False)
pd.DataFrame(snapshots).to_csv(OUT/'legacy_selected_cells.csv',index=False)
new_path=ROOT/'calibration_results/water_boundary_revision_20261211/oxygen_limit_audit/cases.csv'
new=pd.read_csv(new_path)
new_summary={'source':str(new_path),'n_over_limit':int((new.current_over_limit>=1).sum()),
             'min_air_stoich':float(new.air_stoich.min()),
             'worst':new.loc[new.current_over_limit.idxmax()].to_dict()}
checkpoint=ROOT/'calibration_results/water_boundary_revision_20261211/ramp_well_mixed_equilibrium_20261211_021511_939/ramp_checkpoint.mat'
with h5py.File(checkpoint,'r') as f:
    coolant=f['failure_event/diagnostics/boundary_input/coolant']
    new_summary['checkpoint']=str(checkpoint)
    new_summary['actual_coolant_L_min']=scalar(coolant,'volume_flow_m3_s')*60000
    new_summary['actual_coolant_in_C']=scalar(coolant,'T_in_K')-273.15
combined=[]
for folder in ['combined_NTNP_240_20261211_threads4','combined_NTNP_240_20261211_air16_continued']:
    directory=ROOT/'calibration_results'/folder
    summary=json.loads((directory/'summary.json').read_text(encoding='utf-8-sig'))
    ceiling=pd.read_csv(directory/'oxygen_ceiling.csv')
    worst=ceiling.loc[ceiling.current_over_limit.idxmax()]
    combined.append({'directory':str(directory),'completed':summary['completed'],
                     'last_accepted_t_s':summary['last_accepted_t_s'],
                     'failed_t_s':summary['failed_t_s'],'condition':summary['condition'],
                     'diagnosed_times_s':sorted(ceiling.t_s.unique().tolist()),
                     'worst_diagnosed_row':worst.to_dict(),
                     'over_limit_row_count':int((ceiling.current_over_limit>1).sum())})
for path in [extract/'condition_coupling_phase_cell.csv',extract/'condition_coupling_stack_time.csv',
             extract/'condition_coupling_summary.csv',new_path]:
    source_records.append({'file':str(path),'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
report={'raw_profiles':profiles,'legacy_coupled':condition,'new_frozen_state':new_summary,
        'current_combined_checks':combined,
        'table_sources':source_records,
        'scope_notes':['Raw complete profiles and four-condition extracted summaries have different RH/stoichiometry.',
                       'The extracted four-condition tables do not contain per-cell air flow histories.',
                       'Positive legacy CCL oxygen is not a test of the newer local-ORR transport ceiling.',
                       'The optional membrane-side estimate uses the supplied legacy code, not a rerun.']}
(OUT/'audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')

# Scientific figure of one complete legacy run, without mixing model versions.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
font=Path('C:/Windows/Fonts/msyh.ttc')
if font.exists():
    font_manager.fontManager.addfont(str(font))
    plt.rcParams['font.family']=font_manager.FontProperties(fname=str(font)).get_name()
plt.rcParams['axes.unicode_minus']=False
spatial=pd.read_csv(OUT/'legacy_all_cell_profile.csv')
fig,axes=plt.subplots(1,3,figsize=(13.5,4),layout='constrained')
for time,color in [(202,'#426f9a'),(210,'#c66936')]:
    for ax,col,scale in zip(axes,['flow','stoich','pO2'],[1000,1,.001]):
        suffix={'flow':'_kg_s','stoich':'','pO2':'_Pa'}[col]
        ax.plot(spatial.cell_id,spatial[f'{col}_{time}{suffix}']*scale,
                label=f'{time} s',color=color,lw=1.8)
for ax,label in zip(axes,['单片空气入口质量流量 / (g/s)','空气化学计量比 ST','CCL 平均氧分压 / kPa']):
    ax.set(xlabel='单片编号',ylabel=label,xlim=(1,350))
    ax.grid(alpha=.2)
    ax.legend(frameon=False)
axes[1].axhline(1,color='#777777',ls='--',lw=1)
axes[1].set_ylim(bottom=.95)
fig.suptitle('旧版完整飞行结果：后段流量偏低，旧模型计算的 CCL 氧分压仍为正\n正常温度/正常压力；目标 ST=1.6；阴极 RH=100%；旧冷却设置 900 L/min、75°C',fontsize=11)
fig.savefig(OUT/'legacy_air_oxygen_spatial.png',dpi=180)
plt.close(fig)
print('OUTPUT',OUT)
for r in profiles:
    print(Path(r['file']).name, 'STmin',r['minimum_air_stoich'],'pO2min',r['minimum_pO2_ccl_Pa'],
          'CCL cells',len(r['ccl_cells']),'flags',r['flags'],'STcheck',r['stoich_rebuild_max_error'])
print(pd.DataFrame(condition).to_string(index=False))
print('NEW',json.dumps(new_summary,ensure_ascii=False))
