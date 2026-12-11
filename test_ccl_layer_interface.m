function report=test_ccl_layer_interface()
%TEST_CCL_LAYER_INTERFACE Software checks, not experimental validation.
% No inputs. Returns measured differences for layer ports and field response.
root=fileparts(mfilename('fullpath')); addpath(root,fullfile(root,'pemfc_potential'));
p=ccl_life_default_params(struct('boundary',struct('mode','H2Air'), ...
    'output',struct('ui_update_every_substeps',0)));
s=ccl_life_initialize(p); n=p.geometry.N;
[a,ia]=ccl_life_step(s,[.90 .92],353.15,1,1,p,0,struct('voltage_mode','external_linear'));
[b,ib]=ccl_life_step(s,repmat([.90 .92],n,1),353.15,1,1,p,0,struct('voltage_mode','external_layer_linear'));
assert(isequal(a,b),'Uniform scalar and layer histories differ.');
v=linspace(.87,.94,n).';
seed=s; seed.ccl.d(1,1)=p.psd.d_remove*.99;
[z,iz]=ccl_life_step(seed,v,353.15,1,.01,p,0,struct('voltage_mode','external_layer_constant'));
assert(all(iz.remove_events.V==v(iz.remove_events.layer_index)));
assert(isequal(iz.U_input_start_layers_V,v));
assert(isequal(ib.U_input_end_layers_V,repmat(.92,n,1)));
m=ccl_life_metrics(a,p);
assert(abs(sum(m.GSA_layers)-m.GSA)<=100*eps(m.GSA));
map=ccl_coupling_layer_map(linspace(0,p.geometry.L,n+1),p.geometry);
ids=1:n; assert(isequal(ids(map.performance_to_life(map.life_to_performance)),ids));
h=ccl_life_health({a},p,1,1); assert(max(abs(h.cathode_area_retention-flipud(m.area_retention_layers).'))==0);
% Two layers cannot be mistaken for two temporal endpoints.
p2=ccl_life_default_params(struct('geometry',struct('N',2), ...
    'output',struct('ui_update_every_substeps',0)));
[~,i2]=ccl_life_step(ccl_life_initialize(p2),[.88;.94],353.15,1,.01,p2,0, ...
    struct('voltage_mode','external_layer_constant'));
assert(isequal(i2.U_input_end_layers_V,[.88;.94]));
p1=ccl_life_default_params(struct('geometry',struct('N',1), ...
    'output',struct('ui_update_every_substeps',0)));
[s1,i1]=ccl_life_step(ccl_life_initialize(p1),[.88 .94],353.15,1,.01,p1,0, ...
    struct('voltage_mode','external_layer_linear'));
assert(isequal(i1.U_input_end_layers_V,.94)&&isfinite(s1.ccl.cPt));
[c,g,k,tr,num,area]=pemfc_potential_parameters();
pp=struct('constants',c,'geometry',g,'kinetics',k,'transport',tr,'area',area);
bc=struct('J_A_m2',1e4,'T_K',353.15,'P_a_Pa',2e5,'P_c_Pa',2e5,'C_H2_ch',40,'C_O2_ch',7);
w=struct('lambda_a',14,'lambda_c',14,'lambda_m',14,'s_a',[.1 .1 .1],'s_c',[.1 .1 .1]);
h1=pemfc_stage1_health(.8,1,linspace(0,g.L_c_m,num.N_c+1));
h2=h1; h2.cathode_area_retention(1,:)=[.6*ones(1,5),ones(1,5)];
[e1,guess]=pemfc_potential_batch(bc,w,h1,pp,num,[]);
[e2,~]=pemfc_potential_batch(bc,w,h2,pp,num,guess);
assert(max(abs(e1.ccl.U_c_layers_RHE_V-e2.ccl.U_c_layers_RHE_V))>0);
hzero=h1; hzero.cathode_area_retention(1,1)=0;
[ez,~]=pemfc_potential_batch(bc,w,hzero,pp,num,guess);
assert(all(isfinite(ez.ccl.U_c_layers_RHE_V))&&ez.ccl.cathode_area_retention_layers(1)==0);
hzero.cathode_area_retention(:)=0;
rejected=false;
try
    pemfc_stage1_health(hzero,1,hzero.ccl_layer_edges_m);
catch
    rejected=true;
end
assert(rejected,'Entirely inactive cell was accepted.');
report=struct('uniform_state_difference',0,'layer_event_count',height(iz.remove_events), ...
    'nonuniform_layer_voltage_difference_V',max(abs(e1.ccl.U_c_layers_RHE_V-e2.ccl.U_c_layers_RHE_V)), ...
    'same_reported_ecsa',h1.ECSA_factor_cell,'pt_state_finite',all(isfinite(z.ccl.cPt)), ...
    'scalar_used_last_V',ia.V_end,'one_layer_finite',true,'zero_area_layer_finite',true);
disp(report);
end
