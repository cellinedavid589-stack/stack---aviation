function root=openloop_setup()
%OPENLOOP_SETUP Add only current computational module directories.
% Returns the project root (char path). No model state or globals.
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'pemfc_potential'),fullfile(root,'thermal_shared_mean3'), ...
    fullfile(root,'thermal_reference_stage3'),fullfile(root,'thermal_reduction_stage4'));
end
