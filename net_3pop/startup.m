function startup()
    % Get project root path
    proj_root = fileparts(mfilename('fullpath'));
    
    % Add src and its subfolders to path
    addpath(genpath(fullfile(proj_root, 'src')));
    
    % Add tests to path
    addpath(genpath(fullfile(proj_root, 'tests')));

    % Initialize any other project-specific settings
    disp('proj_overlap paths configured successfully');
end