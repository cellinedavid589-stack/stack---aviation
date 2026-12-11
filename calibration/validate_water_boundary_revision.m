function report=validate_water_boundary_revision()
%VALIDATE_WATER_BOUNDARY_REVISION Independent water/phase/public-port checks.
% No input. Uses saved explicit SI cases; freezes each executed source set.
% Reports accepted roots and failed candidates separately, without fitting,
% tolerance relaxation, replacing historical evidence, or flight advancement.
root=fileparts(fileparts(mfilename('fullpath'))); oldpath=path;
cleanup=onCleanup(@() path(oldpath));
addpath(root,fullfile(root,'pemfc_potential'));
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
base=fullfile(root,'calibration_results','water_boundary_revision_20261211');
out=fullfile(base,['run_' stamp]); mkdir(out); mkdir(fullfile(out,'source_used'));
refdir=fullfile(out,'reference_source'); mkdir(refdir);
source=fileread(fullfile(base,'source_before','pemfc_water_flux_residual.m'));
source=strrep(source,'function [res,s,a]=pemfc_water_flux_residual(', ...
    'function [res,s,a]=water_before_residual(');
fid=fopen(fullfile(refdir,'water_before_residual.m'),'w'); assert(fid>=0);
fprintf(fid,'%s',source); fclose(fid); addpath(refdir);
saved=load(fullfile(root,'calibration_results','xie_water_continuity_20261211','review.mat'),'report');
report=struct('output_dir',out,'cases',{cell(0,1)},'rows',table(),'ports',table());
for k=1:numel(saved.report.cases)
    pt=saved.report.cases{k}; b=boundary(pt.boundary);
    [g,~]=pemfc_water_parameters(pt.geometry.A_act_m2);
    g.L_m=pt.geometry.L_m; g.porosity=pt.geometry.porosity; g.dh_m=pt.geometry.dh_m;
    run_case(pt.case_id,b,g,pt.material,[],pt);
end
% Separately isolate the boundary term and test asymmetric area handling.
pt=saved.report.cases{9}; b=boundary(pt.boundary);
[g,~]=pemfc_water_parameters(pt.geometry.A_act_m2);
g.A_exchange_c_m2=pt.geometry.A_in_m2; g.A_exchange_a_m2=pt.geometry.A_in_m2;
run_case('only_remove_channel_term',b,g,pt.material,[],pt);
g.A_exchange_c_m2=.014605; g.A_exchange_a_m2=.5*.014605;
run_case('asymmetric_exchange_area',b,g,pt.material,[],pt);
report.channel=channel_checks();
save_report();

savedp=load(fullfile(root,'calibration_results','water_flux_repair_20261210_105629_628','flux_repair.mat'),'r');
prior=savedp.r; num=struct('mode','cached_fast','verbose_timing',false,'potential',prior.field_numerics);
for k=1:5
    pt=prior.points{k,1}; in=pt.input;
    p=struct('n',1,'A_act',pt.geometry.A_act_m2,'model','potential_field','potential',prior.parameters);
    [p.water_geometry,p.water_material]=pemfc_water_parameters(p.A_act);
    p.water_channel_model='prescribed';
    in.health=pemfc_stage1_health(1,1,linspace(0,p.potential.geometry.L_c_m,num.potential.N_c+1).');
    ref=report.cases{18+k}; row=struct('case_id',string(ref.case_id), ...
        'valid',false,'independent_voltage_V',NaN,'public_voltage_V',NaN, ...
        'voltage_difference_V',NaN,'warm_difference_V',NaN,'water_residual_inf',NaN,'reason',"");
    if ref.diagnostics.valid
        try
            s=ref.state; w=struct('lambda_a',s.lamda(3),'lambda_c',s.lamda(1), ...
                'lambda_m',s.lamda(2),'s_a',s.s_a(1:3),'s_c',s.s_c(1:3));
            e=pemfc_potential_batch(pt.electrical_boundary,w,1,prior.parameters,prior.field_numerics,[]);
            [cold,cache,d,t]=pemfc_stage1_performance(in,p,num,[]);
            [warm,~,dw]=pemfc_stage1_performance(in,p,num,cache);
            row.valid=d.valid && dw.valid; row.independent_voltage_V=e.V_cell_V;
            row.public_voltage_V=cold.V_cell_V; row.voltage_difference_V=abs(cold.V_cell_V-e.V_cell_V);
            row.warm_difference_V=abs(warm.V_cell_V-cold.V_cell_V); row.water_residual_inf=t.water_residual_inf;
            assert(row.valid && row.voltage_difference_V<1e-8 && row.warm_difference_V<1e-8, ...
                'WaterBoundary:PortMismatch','Independent/public water and voltage differ.');
            % Geometry changes must invalidate a cached water solution.
            changed=p; changed.water_geometry.A_exchange_c_m2=.9*p.water_geometry.A_exchange_c_m2;
            [~,~,~,tc]=pemfc_stage1_performance(in,changed,num,cache);
            assert(~tc.cache_reused,'WaterBoundary:StaleGeometry','Geometry cache was reused.');
        catch err
            row.valid=false; row.reason=string(err.identifier)+": "+string(err.message);
        end
    else
        row.reason="independent_water_invalid";
    end
    report.ports=[report.ports;struct2table(row)]; save_report();
end
bad=num; bad.water_numerics=struct('max_iterations',1); report.failure_rejected=false;
try
    pemfc_stage1_performance(in,p,bad,[]);
catch err
    report.failure_identifier=err.identifier;
    report.failure_rejected=strcmp(err.identifier,'OutputV:WaterNotConverged');
end
assert(report.failure_rejected,'WaterBoundary:FailurePublished','Unfinished solve was not rejected.');
files={'pemfc_water_parameters.m','pemfc_water_flux_residual.m','pemfc_water_steady.m', ...
    'pemfc_water_diffusivity.m','pemfc_water_sorption.m','pemfc_channel_water_equilibrium.m', ...
    'pemfc_stage1_parameters.m','pemfc_stage1_legacy_performance.m','Output_V.m','Post_Output_V.m', ...
    'calibration/validate_water_boundary_revision.m'};
report.static=struct();
for k=1:numel(files)
    [~,name,ext]=fileparts(files{k});
    copyfile(fullfile(root,files{k}),fullfile(out,'source_used',[name ext]));
    report.static.(name)=checkcode(fullfile(root,files{k}),'-id');
end
save_report(); disp(report.rows); disp(report.ports); disp(report.channel);
fprintf('OUTPUT_DIR=%s\n',out);

    function run_case(label,b,g,m,initial,pt)
        [s,d]=pemfc_water_steady(b,g,m,struct('residual_tol',1e-9),initial);
        [new,~,a]=pemfc_water_flux_residual(d.x,b,g,m);
        [expected,~,old]=water_before_residual(d.x,pt.boundary,pt.geometry,m);
        cs=old.vapor_exchange_coefficient_m_s;
        hn=cs.*[g.A_exchange_c_m2 g.A_exchange_a_m2]/pt.geometry.A_in_m2;
        face=old.reconstructed_vapor_nodes_mol_m3([1 5]);
        delta=(hn-cs).*(face-[b.C_channel_c_mol_m3 b.C_channel_a_mol_m3]) ...
            -old.channel_phase_correction_mol_m2_s;
        expected(11:12)=expected(11:12)+delta.'/a.flux_scale_mol_m2_s;
        difference=norm(new-expected,Inf);
        assert(difference<1e-10,'WaterBoundary:UnexpectedEquation','Unexpected residual change.');
        assert(isequal(new,pemfc_water_flux_residual(d.x,b,g,m)));
        item=struct('case_id',label,'boundary',b,'geometry',g,'material',m, ...
            'initial',initial,'state',s,'diagnostics',d,'expected_residual_difference',difference);
        report.cases{end+1,1}=item;
        report.rows=[report.rows;table(string(label),d.valid,d.domain_valid,d.scaled_residual_inf, ...
            string(d.optimizer_output.reason),s.lamda(1),s.lamda(2),s.lamda(3), ...
            a.total_balance_mol_m2_s,difference,'VariableNames',{'case_id','valid','domain_valid', ...
            'residual_inf','reason','lambda_c','lambda_m','lambda_a','water_balance_mol_m2_s', ...
            'expected_residual_difference'})];
        save_report(); fprintf('%s valid=%d residual=%.6g lambda=[%.6g %.6g %.6g]\n', ...
            label,d.valid,d.scaled_residual_inf,s.lamda);
    end
    function save_report()
        save(fullfile(out,'validation.mat'),'report');
        writetable(report.rows,fullfile(out,'water_cases.csv'));
        if ~isempty(report.ports), writetable(report.ports,fullfile(out,'ports.csv')); end
    end
end

function b=boundary(old)
b=rmfield(old,{'C_in_c_mol_m3','C_in_a_mol_m3'});
b.C_channel_c_mol_m3=old.C_in_c_mol_m3; b.C_channel_a_mol_m3=old.C_in_a_mol_m3;
end

function rows=channel_checks()
[g,m]=pemfc_water_parameters(.034925);
p=struct('A_act_m2',g.A_act_m2,'R_J_mol_K',m.R_J_mol_K,'h_fg_J_mol',m.h_fg_J_mol);
base=struct('T_K',333.15,'P_Pa',246458.10183048673,'n_dry_in_mol_s',[.21 .79], ...
    'n_dry_consumed_mol_s',[0 0],'n_vapor_in_mol_s',.03,'n_liquid_in_mol_s',0);
zero=struct('N_vapor_mol_m2_s',0,'N_liquid_mol_m2_s',0); rows=table();
for k=1:8
    in=base; f=zero; expected=true;
    switch k
        case 1, label='undersaturated';
        case 2, label='supersaturated'; in.n_vapor_in_mol_s=.10180711074707072;
        case 3, label='liquid_evaporation'; in.n_liquid_in_mol_s=.02;
        case 4, label='MEA_flux_and_reaction'; f.N_vapor_mol_m2_s=.01; f.N_liquid_mol_m2_s=.06; in.n_dry_consumed_mol_s=[.1 0];
        case 5, label='low_pressure'; in.P_Pa=1e4; in.n_liquid_in_mol_s=.02;
        case 6, label='reactant_starved'; in.n_dry_consumed_mol_s=[.22 0]; expected=false;
        case 7, label='water_starved'; f.N_vapor_mol_m2_s=-2; expected=false;
        case 8, label='no_dry_flow'; in.n_dry_consumed_mol_s=in.n_dry_in_mol_s; expected=false;
    end
    [o,d]=pemfc_channel_water_equilibrium(in,f,p); assert(d.valid==expected);
    vapor=NaN; liquid=NaN; rh=NaN; heat=NaN; balance=NaN;
    if d.valid
        vapor=o.n_vapor_out_mol_s; liquid=o.n_liquid_out_mol_s; rh=o.RH; heat=o.Q_phase_W;
        balance=max(abs([d.vapor_balance_mol_s d.liquid_balance_mol_s d.total_water_balance_mol_s]));
        assert(balance<1e-14 && all(o.gas_y_mol>=0) && abs(sum(o.gas_y_mol)-1)<1e-14);
        if k==2, assert(abs(liquid-.013999305141129278)<1e-14 && abs(rh-1)<1e-14); end
        if k==3 || k==5, assert(liquid==0 && heat<0); end
    end
    rows=[rows;table(string(label),d.valid,string(d.reason),vapor,liquid,rh,heat,balance, ...
        'VariableNames',{'case_id','valid','reason','vapor_mol_s','liquid_mol_s','RH','phase_heat_W','balance_mol_s'})];
end
end
