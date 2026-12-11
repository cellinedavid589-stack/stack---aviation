function s = thermal_shared_initial(p,T_initial_K)
%THERMAL_SHARED_INITIAL Specified uniform solid state, not pre-equilibrium.
% p: thermal parameters; T_initial_K: positive scalar K. s.T_K is
% (2N+1)x1 ordered [B0 M1 B1 ... MN BN]; energies are cumulative J.
% No solver/global/I/O. Invalid temperature fails before creating a state.
validateattributes(T_initial_K,{'double'},{'scalar','real','finite','positive'});
s.t_s = 0; s.T_K = repmat(T_initial_K,p.n_state,1);
s.T_initial_K = s.T_K;
s.E_source_J = zeros(p.n,1); s.E_left_J = zeros(p.n,1);
s.E_right_J = zeros(p.n,1); s.E_cool_J = zeros(p.n+1,1);
end
