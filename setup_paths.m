function setup_paths()
% Add the source folders to the MATLAB path. Run once per session.
root = fileparts(mfilename('fullpath'));
addpath(root, genpath(fullfile(root, 'src')));
end
