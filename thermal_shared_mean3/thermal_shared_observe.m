function o = thermal_shared_observe(p,m,s,Q,b)
%THERMAL_SHARED_OBSERVE Endpoint rates and independent solid/energy accounts.
% p/m: explicit thermal parameters/assembly; s: thermal-only state; Q Nx1 W;
% b: coolant boundary. Outputs N internal and N+1 board arrays, K/W/J.
% At t=0 Q may be NaN to label an unapplied source; no initial flux or CCL
% reconstruction is inferred. Cooling and stored energies remain defined.
% No integration, clipping, state mutation, globals or I/O.
z = s.T_K-p.Tref_K; theta_in = b.T_in_K-p.Tref_K;
o.T_M_K = s.T_K(m.im); o.T_B_K = s.T_K(m.ib);
o.T_CCL_reconstructed_K = p.Tref_K+m.CCL_T*z+m.CCL_Q*Q;
o.Q_source_W = Q;
o.Q_left_W = m.J_L*z+m.D_L*Q;
o.Q_right_W = m.J_R*z+m.D_R*Q;
o.Q_board_from_left_W = m.plate_from_left_T*z+m.plate_from_left_Q*Q;
o.Q_board_from_right_W = m.plate_from_right_T*z+m.plate_from_right_Q*Q;
o.Q_cool_W = m.G_W_K.*(o.T_B_K-b.T_in_K);
o.T_out_K = b.T_in_K+o.Q_cool_W./m.flow_cp_W_K;
o.enthalpy_residual_W = m.flow_cp_W_K.*(o.T_out_K-b.T_in_K)-o.Q_cool_W;
o.dT_dt_K_s = m.A*z+m.B*Q+m.U*theta_in;
o.storage_M_W = p.C_M_J_K*o.dT_dt_K_s(m.im);
o.storage_B_W = p.C_B_J_K*o.dT_dt_K_s(m.ib);
o.rate_residual_M_W = o.storage_M_W-Q+o.Q_left_W+o.Q_right_W;
o.rate_residual_B_W = o.storage_B_W-o.Q_board_from_left_W-o.Q_board_from_right_W+o.Q_cool_W;
o.E_source_J = s.E_source_J; o.E_left_J = s.E_left_J;
o.E_right_J = s.E_right_J; o.E_cool_J = s.E_cool_J;
o.E_board_from_left_J = [0;s.E_right_J];
o.E_board_from_right_J = [s.E_left_J;0];
stored = p.C_J_K.*(s.T_K-s.T_initial_K);
o.delta_E_M_J = stored(m.im); o.delta_E_B_J = stored(m.ib);
o.delta_E_solid_J = sum(stored);
o.residual_M_J = s.E_source_J-s.E_left_J-s.E_right_J-o.delta_E_M_J;
o.residual_B_J = o.E_board_from_left_J+o.E_board_from_right_J-s.E_cool_J-o.delta_E_B_J;
o.residual_stack_J = sum(s.E_source_J)-sum(s.E_cool_J)-sum(stored);
o.m_dot_kg_s = b.m_dot_kg_s(:); o.G_W_K = m.G_W_K;
o.coolant_boundary = b;
end
