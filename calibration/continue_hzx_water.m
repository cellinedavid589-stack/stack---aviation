function c=continue_hzx_water(out)
%CONTINUE_HZX_WATER Track two identified roots through imposed current steps.
% out: result directory. Interpolated points are numerical continuation only;
% tabulated v018 point boundaries are included exactly. No dynamic stability
% is inferred. A failed step ends its path; failed roots are never propagated.
d=load(fullfile(out,'recomputed.mat'),'r'); r=d.r;
c=struct('rows',table(),'points',{{}});
for bound=1:2
    ids=find(r.rows.variant=="legacy" & r.rows.boundary_mode==bound & r.rows.valid);
    p=cell(1,5);
    for i=1:5
        hit=ids(arrayfun(@(id) r.points{id}.index==i,ids)); p{i}=r.points{hit(1)};
    end
    roots=r.rows(ids(r.rows.column(ids)=="E"),:);
    [~,lo]=min(roots.lambda_m); [~,hi]=max(roots.lambda_m);
    startids=[roots.id(lo),roots.id(hi)];
    for branch=1:2
        s=r.points{startids(branch)}.state;
        for direction=1:2
            order=1:5; if direction==2, order=5:-1:1; end
            failed=false;
            for segment=1:4
                i0=order(segment); i1=order(segment+1);
                weights=linspace(0,1,6); if segment>1, weights=weights(2:end); end
                for w=weights
                    b=p{i0}.boundary;
                    fields=fieldnames(b);
                    for q=1:numel(fields)
                        key=fields{q}; b.(key)=(1-w)*p{i0}.boundary.(key)+w*p{i1}.boundary.(key);
                    end
                    [sn,dg]=hzx_water_steady(b,p{1}.geometry,p{1}.material,struct(),s,'legacy');
                    c.points{end+1}=struct('boundary',b,'state',sn,'diagnostics',dg,'boundary_mode',bound, ...
                        'branch',branch,'direction',direction,'from_index',i0,'to_index',i1,'weight',w);
                    c.rows=[c.rows;table(numel(c.points),bound,branch,direction,b.j_A_m2/1e4, ...
                        sn.lamda(3),sn.lamda(2),sn.lamda(1),dg.valid,dg.scaled_residual_inf, ...
                        'VariableNames',{'id','boundary_mode','branch','direction','j_A_cm2','lambda_a','lambda_m', ...
                        'lambda_c','valid','scaled_residual'})];
                    if ~dg.valid, failed=true; break; end
                    s=sn;
                end
                if failed, break; end
            end
            fprintf('Continuation b%d branch%d direction%d: lastlambda=%.6f failed=%d\n',bound,branch,direction,s.lamda(2),failed);
            if failed, break; end
        end
    end
end
save(fullfile(out,'continuation.mat'),'c','-v7.3'); writetable(c.rows,fullfile(out,'continuation.csv'));
copyfile([mfilename('fullpath') '.m'],fullfile(out,'source_used'));
end
