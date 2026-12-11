function report=probe_mixed_channel_field_limit()
%PROBE_MIXED_CHANNEL_FIELD_LIMIT Diagnose the saved 202 s electrical failure.
% Same solved water/T/P/composition, equations, mesh and residual tolerance.
% Compare cold and previous accepted-field guesses with the SAME saved
% 40-iteration budget. The failure text reports the stopping iteration,
% not the budget. Retain failed cases; no fallback/source modification.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
base=fullfile(root,'calibration_results','water_boundary_revision_20261211');
origin=fullfile(base,'ramp_well_mixed_equilibrium_20261211_021511_939','ramp_checkpoint.mat');
z=load(origin,'failed_water','failure_event','params','numerics','sim','health');
d=z.failed_water; ex=z.failure_event.diagnostics.performance_exchange;
p=z.params.performance; [g,m]=pemfc_water_parameters(p.A_act);
num=z.numerics.performance.potential;
report=struct('origin',origin,'saved_numerics',num, ...
    'outer_iteration',z.failure_event.diagnostics.iteration,'rows',table(),'failures',{cell(0,1)});
for i=1:numel(ex.T_rep_K)
    wd=d.water.cells{i}; assert(wd.valid);
    cs=pemfc_stage1_saturation_pressure(ex.T_rep_K(i))/(m.R_J_mol_K*ex.T_rep_K(i));
    b=struct('T_K',ex.T_rep_K(i),'j_A_m2',ex.j_A_m2,'P_c_Pa',ex.air.P_pre_abs_Pa(i), ...
        'P_a_Pa',ex.hyd.P_pre_abs_Pa(i),'C_channel_c_mol_m3',wd.x(17)*cs,'C_channel_a_mol_m3',wd.x(18)*cs);
    [~,s]=pemfc_water_flux_residual(wd.x(1:16),b,g,m);
    eb=struct('J_A_m2',b.j_A_m2,'T_K',b.T_K,'P_c_Pa',b.P_c_Pa,'P_a_Pa',b.P_a_Pa, ...
        'C_O2_ch',d.reactant_channel.C_O2_mol_m3(i),'C_H2_ch',d.reactant_channel.C_H2_mol_m3(i));
    w=struct('lambda_a',s.lamda(3),'lambda_c',s.lamda(1),'lambda_m',s.lamda(2),'s_a',s.s_a(1:3),'s_c',s.s_c(1:3));
    area=p.potential.area; area.c=area.c(:).*z.health.cathode_area_retention(i,:).';
    for cold=[false true]
        guess=[]; if ~cold, guess=z.sim.cache.performance.field_guesses{i}; end
        valid=true; message=""; residual=NaN; it=NaN;
        try
            q=pemfc_potential_solve(eb,w,area,p.potential.geometry,p.potential.kinetics,p.potential.transport,p.potential.constants,num,guess);
            residual=q.diagnostics.residual_inf; it=q.diagnostics.iterations_c;
        catch err, valid=false; message=string(err.identifier)+": "+string(err.message); end
        if ~valid
            report.failures{end+1,1}=struct('cell_id',i,'cold',cold,'boundary',eb,'water',w,'area',area,'guess',guess,'message',message);
        end
        report.rows=[report.rows;table(i,cold,valid,it,residual,message, ...
            'VariableNames',{'cell_id','cold','valid','iterations_c','residual_inf','message'})];
    end
end
out=fullfile(base,'field_start_probe'); if ~isfolder(out), mkdir(out); end
save(fullfile(out,'probe.mat'),'report'); writetable(report.rows,fullfile(out,'cases.csv'));
copyfile([mfilename('fullpath') '.m'],out);
disp(report.saved_numerics); disp(report.rows(~report.rows.valid,:));
fprintf('ALL_VALID=%d MAX_ITER=%d MAX_RES=%.6g\n',all(report.rows.valid),max(report.rows.iterations_c),max(report.rows.residual_inf));
end
