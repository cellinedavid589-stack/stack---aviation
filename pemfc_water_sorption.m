function lambda=pemfc_water_sorption(activity)
%PEMFC_WATER_SORPTION Existing equilibrium ionomer water-content relation.
% activity: real double array, dimensionless. lambda: same-size double
% array, mol H2O per mol SO3. No state update, globals or I/O.
% Preserves the existing 0.003 jump at activity=1 and endpoint extensions
% outside [0,3]. These extensions are code behavior, not validated physics.
% Xie 2020 Eq. (14) supplies the two branches on [0,3]; see document 55.
lambda=NaN(size(activity));
q=activity<0; lambda(q)=.043;
q=activity>=0 & activity<=1; a=activity(q);
lambda(q)=.043+17.81*a-39.85*a.^2+36*a.^3;
q=activity>1 & activity<=3; lambda(q)=14+1.4*(activity(q)-1);
q=activity>3; lambda(q)=16.8;
end
