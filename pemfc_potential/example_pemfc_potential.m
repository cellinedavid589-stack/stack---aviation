function out=example_pemfc_potential(make_plot)
%EXAMPLE_PEMFC_POTENTIAL Manual single-cell check; optional peripheral plot.
% make_plot defaults true. Returns the complete steady solution, no file save.
% Boundary values are the document 32 independent example, not stack data.
if nargin<1, make_plot=true; end
[c,g,k,tr,num,area]=pemfc_potential_parameters();
b=struct('J_A_m2',1e4,'T_K',353.15,'P_a_Pa',2e5,'P_c_Pa',2e5, ...
    'C_H2_ch',40,'C_O2_ch',7);
w=struct('lambda_a',14,'lambda_c',14,'lambda_m',14, ...
    's_a',[.1 .1 .1],'s_c',[.1 .1 .1]);
out=pemfc_potential_solve(b,w,area,g,k,tr,c,num);
fprintf('Cell %.6f V; cathode %.6f to %.6f V vs RHE.\n', ...
    out.V_cell_V,out.U_c_min_RHE_V,out.U_c_max_RHE_V);
if make_plot
    figure('Name','Current-controlled potential example'); tiledlayout(1,3);
    nexttile; plot(out.cathode.x_m*1e6,out.cathode.U_RHE_V,'-o');
    xlabel('CCL: membrane to gas / micrometre'); ylabel('U_c / V vs RHE'); grid on;
    nexttile; plot(out.cathode.x_m*1e6,[out.cathode.phi_s_V out.cathode.phi_p_V]);
    xlabel('CCL / micrometre'); ylabel('Phase potential / V'); legend('Electronic','Protonic'); grid on;
    nexttile; plot(out.cathode.x_mid_m*1e6, ...
        [out.cathode.C_g_mid_mol_m3 out.cathode.C_hat_Pt_mol_m3]);
    xlabel('CCL / micrometre'); ylabel('Gas-equivalent O_2 / mol m^{-3}');
    legend('Pore gas','Pt surface'); grid on;
end
end
