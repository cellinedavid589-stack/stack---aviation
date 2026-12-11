function t=check_water_mechanism_restarts(outdir)
%CHECK_WATER_MECHANISM_RESTARTS Check key ablations from changed water seeds.
% outdir: char/string path returned by analyze_water_current_mechanisms.
% t: table of solver validity, residuals and membrane-lambda differences.
% Persists all states/diagnostics in this experiment directory. This is a
% numerical restart check, not evidence that constitutive physics is correct.
d=load(fullfile(outdir,'mechanisms.mat'),'r'); r=d.r;
shadow=fullfile(outdir,'diagnostic_source'); addpath(shadow);
guard=onCleanup(@() rmpath(shadow));
t=table(); states={};
cases=[1 1;1 5;2 1;2 5;3 1;3 5;4 1;4 5;11 5];
for k=1:size(cases,1)
    z=cases(k,1); i=cases(k,2); p=r.points{z,i};
    for seed=[6 18]
        initial=p.state; initial.lamda_all=ones(1,4)*seed;
        [s,wd]=water_mechanism_solve(p.boundary,p.geometry,p.material,struct(),initial,r.variants(z));
        t=[t;table(r.variants(z).name,i,seed,wd.valid,wd.scaled_residual_inf,s.lamda(2), ...
            s.lamda(2)-p.state.lamda(2),'VariableNames',{'variant','point_index','initial_lambda', ...
            'valid','residual_inf','lambda_m','delta_lambda_m'})]; %#ok<AGROW>
        states{end+1}=struct('state',s,'diagnostics',wd); %#ok<AGROW>
    end
end
writetable(t,fullfile(outdir,'key_restarts.csv'));
save(fullfile(outdir,'key_restarts.mat'),'t','states');
copyfile([mfilename('fullpath') '.m'],fullfile(shadow,'check_water_mechanism_restarts.m'));
disp(t); fprintf('Max valid restart difference: %.4g\n',max(abs(t.delta_lambda_m(t.valid))));
end
