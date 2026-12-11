function [gsa, gsa_layers] = ccl_life_gsa(d, Num, active)
%CCL_LIFE_GSA Geometric surface area of hemispherical Pt particles.
% d: N x M diameter (m); Num: particle counts; active: logical N x M.
% Outputs: total gsa scalar (m2), gsa_layers N x 1 (m2), gas-to-membrane.
% Inactive entries contribute zero; no state changes or file I/O.
if nargin < 3 || isempty(active)
    active = true(size(d));
end
area_particle = 2 * pi .* (d ./ 2).^2;
gsa = sum(area_particle(active) .* Num(active), 'all');
layer_area = zeros(size(d));
layer_area(active) = area_particle(active).*Num(active);
gsa_layers = sum(layer_area,2); % N-by-1 m2, gas-to-membrane order
end
