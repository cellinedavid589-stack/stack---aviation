function r=recompute_hzx_water()
%RECOMPUTE_HZX_WATER Isolated multi-start steady solve of early HZX equations.
% No inputs. Returns r with every state, numerical status and physical audit.
% Reads frozen v018 boundaries and previous HZX results. Writes a new result
% directory only; does not change old source, production core or calibration.
root=fileparts(fileparts(mfilename('fullpath')));
d=load(fullfile(root,'calibration_results','repaired_polarization_20261210_112303_558','analysis.mat'),'r'); base=d.r;
d=load(fullfile(root,'calibration_results','hzx_early_compare_20261210_144538_226','comparison.mat'),'r'); previous=d.r;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
out=fullfile(root,'calibration_results',['hzx_water_newton_' stamp]); mkdir(out);
r=struct('output_dir',out,'rows',table(),'points',{{}},'previous_rows',previous.rows,'targets',base.targets);
variants=["legacy","interface_fixed","conservative"];
seeds=["default","uniform6","uniform18","old_return","current_root"];
for mode=1:3
    for bound=1:2
        for i=1:5
            p=base.points{i}; b=p.water_boundary;
            if bound==2, b=base.points{3}.water_boundary; b.j_A_m2=p.water_boundary.j_A_m2; end
            prev=previous.points{bound,i};
            for k=1:numel(seeds)
                initial=[];
                if k==2 || k==3
                    initial=prev.current_state;
                    initial.Pl_all=[repmat(b.P_c_Pa,1,4),repmat(b.P_a_Pa,1,4)];
                    seed=6; if k==3, seed=18; end
                    initial.lamda_all(:)=seed;
                elseif k==4, initial=prev.diagnostics.state;
                elseif k==5, initial=prev.current_state;
                end
                watch=tic;
                [s,dg]=hzx_water_steady(b,p.water_geometry,p.water_material,struct('max_iterations',250),initial,char(variants(mode)));
                pt=struct('variant',variants(mode),'boundary_mode',bound,'index',i,'seed',seeds(k), ...
                    'boundary',b,'geometry',p.water_geometry,'material',p.water_material,'state',s,'diagnostics',dg, ...
                    'input',p.input,'elapsed_s',toc(watch));
                r.points{end+1}=pt;
                a=dg.audit;
                r.rows=[r.rows;table(numel(r.points),variants(mode),bound,string(base.targets.source_column(i)),seeds(k), ...
                    b.j_A_m2/1e4,s.lamda(3),s.lamda(2),s.lamda(1),dg.valid,dg.scaled_residual_inf, ...
                    dg.optimizer_output.iterations,string(dg.optimizer_output.reason), ...
                    a.dissolved_balance_mol_m2_s/a.generation_mol_m2_s,a.total_balance_mol_m2_s/a.generation_mol_m2_s, ...
                    pt.elapsed_s,'VariableNames',{'id','variant','boundary_mode','column','seed','j_A_cm2', ...
                    'lambda_a','lambda_m','lambda_c','valid','scaled_residual','iterations','reason', ...
                    'dissolved_balance_over_generation','total_balance_over_generation','elapsed_s'})];
                fprintf('%s b%d %s %s valid=%d lambda=[%.5f %.5f %.5f] res=%.2g it=%d %s\n', ...
                    variants(mode),bound,string(base.targets.source_column(i)),seeds(k),dg.valid, ...
                    s.lamda(3),s.lamda(2),s.lamda(1),dg.scaled_residual_inf,dg.optimizer_output.iterations,dg.optimizer_output.reason);
            end
            save(fullfile(out,'recomputed.mat'),'r','-v7.3'); writetable(r.rows,fullfile(out,'multistart.csv'));
        end
    end
end
mkdir(fullfile(out,'source_used'));
for file=["recompute_hzx_water.m","hzx_water_steady.m","hzx_water_flux_residual.m"]
    copyfile(fullfile(root,'calibration',file),fullfile(out,'source_used'));
end
copyfile('E:/DeskTop/主要科研/tFNM/HZX_stack/Output_V.m',fullfile(out,'source_used','original_Output_V.m'));
fprintf('ARTIFACT_DIR=%s\n',out);
end
