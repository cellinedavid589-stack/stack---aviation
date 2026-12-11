function mode = ccl_life_normalize_boundary_mode(mode)
%CCL_LIFE_NORMALIZE_BOUNDARY_MODE Normalize supported Pt2+ boundary modes.

if nargin < 1 || isempty(mode)
    mode = 'H2Air';
    return;
end

key = upper(regexprep(char(mode), '[^A-Za-z0-9]', ''));
switch key
    case 'H2AIR'
        mode = 'H2Air';
    case 'H2N2'
        mode = 'H2N2';
    otherwise
        error('ccl_life_normalize_boundary_mode:unsupportedMode', ...
            'Unsupported boundary.mode "%s". Use H2Air or H2N2.', ...
            char(mode));
end
end
