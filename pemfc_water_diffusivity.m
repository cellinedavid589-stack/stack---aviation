function D=pemfc_water_diffusivity(lambda,T_K)
%PEMFC_WATER_DIFFUSIVITY Existing piecewise ionomer water diffusivity.
% lambda: real double array, dimensionless H2O/SO3. T_K: positive double
% scalar, same-size array, or N-by-1 temperatures for N-by-M lambda, in K.
% D: same size as lambda, m2/s. Pure evaluation, no state update or I/O.
% User-approved numerical approximation (2026-12-11): the 3<=lambda<4
% branch ends at 1.622456, the existing high-lambda polynomial at 4.
% The lambda=2 jump, constant dry branch and lambda>=4 cap at 25 remain.
% Continuity at 4 does not establish physical validity or smooth derivatives.
% CL volume-fraction corrections remain the caller's responsibility.
% Source audit and candidate revisions: human read/55_*.md.
f=1e-10*exp(2416*(1/303.15-1./T_K))+zeros(size(lambda));
assert(isequal(size(f),size(lambda)),'PEMFCWater:DiffusivitySize', ...
    'Temperature must be scalar, same-size, or one value per lambda row.');
D=NaN(size(lambda));
q=lambda<2; D(q)=2.693e-10;
q=lambda>=2 & lambda<3; v=lambda(q);
D(q)=f(q).*(.87*(3-v)+2.95*(v-2));
q=lambda>=3 & lambda<4; v=lambda(q);
D(q)=f(q).*(2.95*(4-v)+1.622456*(v-3));
q=lambda>=4; v=min(lambda(q),25);
D(q)=f(q).*(2.563-.33*v+.0264*v.^2-.000671*v.^3);
end
