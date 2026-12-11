function model_root = learning_setup()
%LEARNING_SETUP Add only the curated model folders to the MATLAB path.
% No inputs. Returns an absolute char path. Does not change cwd or equations.
% Start in the extracted package root, outside the original project, to avoid
% MATLAB current-directory precedence. Never use addpath(genpath(...)).
package_root=fileparts(mfilename('fullpath'));
model_root=fullfile(package_root,'model');
folders={'','pemfc_potential','thermal_shared_mean3', ...
    'thermal_reference_stage3','thermal_reduction_stage4','calibration'};
for i=1:numel(folders), addpath(fullfile(model_root,folders{i})); end
keys={'Output_V','run_pemfc_transient_aviation_profile_v1', ...
    'ccl_life_step','pemfc_water_channel_steady','pemfc_potential_solve'};
for i=1:numel(keys)
    resolved=which(keys{i});
    assert(startsWith(resolved,[model_root,filesep],'IgnoreCase',ispc), ...
        'LearningPackage:PathShadow','%s resolves outside package: %s',keys{i},resolved);
end
end
