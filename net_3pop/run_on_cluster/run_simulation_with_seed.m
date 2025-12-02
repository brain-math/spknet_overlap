function run_simulation_with_seed(seed_value, network_size, stdp_type)
% Wrapper function to run 3-population spiking network simulation
% Inputs: 
%   seed_value - the random seed (comes from SLURM_ARRAY_TASK_ID)
%   network_size - 'small' or 'large'
%   stdp_type - 'sym' or 'asym'
%
% This function is designed for the net_3pop project structure:
% /project/bdoiron/xinruo/overlap/net_3pop/
% ├── startup.m
% ├── src/ (with config/, sim/, lib/ subfolders)
% ├── test_code/ (this file location)
% ├── results/
% └── logs/

fprintf('\n=== 3-Population Spiking Network Simulation ===\n');
fprintf('Timestamp: %s\n', datestr(now));
fprintf('MATLAB version: %s\n', version);

try
    % Convert seed to number if it comes as string
    if ischar(seed_value) || isstring(seed_value)
        seed_value = str2double(seed_value);
    end
    
    % Validate inputs
    if ~ismember(network_size, {'small', 'large'})
        error('network_size must be either ''small'' or ''large''');
    end
    if ~ismember(stdp_type, {'sym', 'asym'})
        error('stdp_type must be either ''sym'' or ''asym''');
    end
    
    fprintf('Simulation seed: %d\n', seed_value);
    fprintf('Network size: %s\n', network_size);
    fprintf('STDP type: %s\n', stdp_type);
    
    % Set up project paths
    fprintf('\n--- Setting up net_3pop project paths ---\n');
    setup_net3pop_paths();
    
    % Clear workspace but keep our variables
    close all;
    
    fprintf('\n--- Loading 3-population simulation parameters ---\n');
    
    % 1. Load Parameters
    fprintf('Loading network parameters (%s)...\n', network_size);
    params_net = set_network_parameters(network_size);
    
    fprintf('Loading neuron parameters...\n');
    params_neuron = set_neuron_parameters();
    
    % Set random seed for reproducibility
    rng(seed_value);
    fprintf('Random seed set to: %d\n', seed_value);
    
    fprintf('Loading simulation parameters...\n');
    params_sim = set_simulation_parameters(0, 1000, seed_value);
    
    % Add additional parameters needed for simulation
    params_neuron.sigma1 = 0.8;
    params_neuron.sigma2 = 0.8;
    
    fprintf('Loading STDP parameters (%s)...\n', stdp_type);
    params_stdp = set_stdp_parameters(params_net.J, stdp_type);
    
    fprintf('\n--- Setting up 3-population network ---\n');
    % 2. Setup Network
    params_net.seed = seed_value; % Store seed in network parameters
    fprintf('Generating connection matrix for 3 populations...\n');
    Conn_initial = generate_connection_matrix(params_net);
    fprintf('Connection matrix generated: %dx%d\n', size(Conn_initial, 1), size(Conn_initial, 2));
    
    fprintf('\n--- Running 3-population simulation ---\n');
    % 3. Run Simulation
    tic;
    sim_results = run_network_simulation(Conn_initial, params_net, params_neuron, params_stdp, params_sim);
    simulation_time = toc;
    fprintf('3-population simulation completed in %.2f seconds\n', simulation_time);
    
    fprintf('\n--- Performing analysis ---\n');
    % 4. Basic Analysis
    analysis_results = calculate_firing_rates(sim_results);
    fprintf('Analysis completed\n');
    
    fprintf('\n--- Saving results ---\n');
    % 5. Save Results
    output_dir = fullfile('..', 'results'); % Save to net_3pop/results/
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
        fprintf('Created output directory: %s\n', output_dir);
    end
    
    % Include network size and STDP type in filename
    output_filename = fullfile(output_dir, sprintf('net3pop_results_%s_%s_seed_%d.mat', ...
                                                  network_size, stdp_type, seed_value));
    
    % Save all important data with condition information
    save_data(output_filename, sim_results, analysis_results);

    fprintf('Results saved to: %s\n', output_filename);
    
    % Quick summary
    fprintf('\n=== 3-Population Simulation Summary ===\n');
    fprintf('Project: net_3pop\n');
    fprintf('Condition: %s network, %s STDP\n', network_size, stdp_type);
    fprintf('Seed: %d\n', seed_value);
    fprintf('Simulation time: %.2f seconds\n', simulation_time);
    fprintf('Output file: %s\n', output_filename);
    if isfield(analysis_results, 'mean_firing_rate')
        if iscell(analysis_results.mean_firing_rate) || length(analysis_results.mean_firing_rate) > 1
            fprintf('Mean firing rates by population:\n');
            for i = 1:length(analysis_results.mean_firing_rate)
                fprintf('  Population %d: %.2f Hz\n', i, analysis_results.mean_firing_rate(i));
            end
        else
            fprintf('Overall mean firing rate: %.2f Hz\n', analysis_results.mean_firing_rate);
        end
    end
    fprintf('=== 3-Population simulation completed successfully ===\n\n');
    
catch ME
    % Comprehensive error handling
    fprintf('\n!!! ERROR IN 3-POPULATION SIMULATION !!!\n');
    fprintf('Project: net_3pop\n');
    fprintf('Condition: %s network, %s STDP\n', network_size, stdp_type);
    fprintf('Seed: %d\n', seed_value);
    fprintf('Error message: %s\n', ME.message);
    fprintf('Error identifier: %s\n', ME.identifier);
    
    fprintf('\nError stack trace:\n');
    for i = 1:length(ME.stack)
        fprintf('  [%d] File: %s\n', i, ME.stack(i).file);
        fprintf('      Function: %s (line %d)\n', ME.stack(i).name, ME.stack(i).line);
    end
    
    % Save error information for debugging
    error_dir = fullfile('..', 'results');
    if ~exist(error_dir, 'dir')
        mkdir(error_dir);
    end
    
    error_filename = fullfile(error_dir, sprintf('net3pop_error_%s_%s_seed_%d.mat', ...
                                                network_size, stdp_type, seed_value));
    error_info = struct();
    error_info.ME = ME;
    error_info.seed_value = seed_value;
    error_info.network_size = network_size;
    error_info.stdp_type = stdp_type;
    error_info.project = 'net_3pop';
    error_info.timestamp = datestr(now);
    error_info.matlab_version = version;
    
    save(error_filename, 'error_info');
    fprintf('\nError information saved to: %s\n', error_filename);
    
    % Re-throw error to ensure proper exit code
    rethrow(ME);
end
end

function setup_net3pop_paths()
% Setup project paths for net_3pop structure
% This function navigates from net_3pop/test_code/ to net_3pop/ root and sets up paths

    try
        % Get current script location: /project/bdoiron/xinruo/overlap/net_3pop/test_code/
        wrapper_path = mfilename('fullpath');
        wrapper_dir = fileparts(wrapper_path);
        
        % Navigate to net_3pop project root (one level up from test_code)
        net3pop_root = fileparts(wrapper_dir);
        
        fprintf('Wrapper script location: %s\n', wrapper_dir);
        fprintf('net_3pop project root: %s\n', net3pop_root);
        
        % Method 1: Try to use existing startup.m if it exists in net_3pop/
        startup_path = fullfile(net3pop_root, 'startup.m');
        if exist(startup_path, 'file')
            fprintf('Found net_3pop startup.m, using it for path setup...\n');
            
            % Temporarily change to net_3pop root and run startup
            original_dir = pwd;
            cd(net3pop_root);
            startup();
            cd(original_dir);
            
        else
            % Method 2: Manual path setup (fallback)
            fprintf('startup.m not found in net_3pop, using manual path setup...\n');
            
            % Add src and all its subfolders to path
            src_path = fullfile(net3pop_root, 'src');
            if exist(src_path, 'dir')
                addpath(genpath(src_path));
                fprintf('Added net_3pop src path and all subfolders: %s\n', src_path);
                
                % Show what subdirectories were found
                src_contents = dir(src_path);
                subdirs = src_contents([src_contents.isdir] & ~strcmp({src_contents.name}, '.') & ~strcmp({src_contents.name}, '..'));
                if ~isempty(subdirs)
                    fprintf('  Found subdirectories: %s\n', strjoin({subdirs.name}, ', '));
                end
            else
                error('Critical error: net_3pop src directory not found at %s', src_path);
            end
            
            % Add tests if it exists
            tests_path = fullfile(net3pop_root, 'tests');
            if exist(tests_path, 'dir')
                addpath(genpath(tests_path));
                fprintf('Added net_3pop tests path: %s\n', tests_path);
            end
        end
        
        % Verify that all required functions are accessible
        fprintf('\nVerifying net_3pop function accessibility:\n');
        required_functions = {
            'set_network_parameters', 'set_neuron_parameters', 'set_simulation_parameters', ...
            'set_stdp_parameters', 'generate_connection_matrix', 'run_network_simulation', ...
            'calculate_firing_rates'
        };
        
        missing_functions = {};
        for i = 1:length(required_functions)
            func_name = required_functions{i};
            if exist(func_name, 'file')
                func_location = which(func_name);
                fprintf('  ✓ %s: %s\n', func_name, func_location);
            else
                fprintf('  ✗ %s: NOT FOUND\n', func_name);
                missing_functions{end+1} = func_name;
            end
        end
        
        if ~isempty(missing_functions)
            error('Missing required functions in net_3pop: %s', strjoin(missing_functions, ', '));
        end
        
        fprintf('All net_3pop required functions found successfully!\n');
        
    catch ME
        fprintf('ERROR in net_3pop path setup: %s\n', ME.message);
        
        % Show current MATLAB path for debugging
        fprintf('\nCurrent MATLAB path (first 10 entries):\n');
        path_cell = strsplit(path, pathsep);
        for i = 1:min(10, length(path_cell))
            fprintf('  %s\n', path_cell{i});
        end
        if length(path_cell) > 10
            fprintf('  ... and %d more entries\n', length(path_cell) - 10);
        end
        
        % Show directory contents for debugging
        fprintf('\nDebugging directory structure:\n');
        wrapper_dir = fileparts(mfilename('fullpath'));
        net3pop_root = fileparts(wrapper_dir);
        
        fprintf('Contents of net_3pop root (%s):\n', net3pop_root);
        if exist(net3pop_root, 'dir')
            root_contents = dir(net3pop_root);
            for i = 1:length(root_contents)
                if root_contents(i).isdir && ~strcmp(root_contents(i).name, '.') && ~strcmp(root_contents(i).name, '..')
                    fprintf('  [DIR]  %s\n', root_contents(i).name);
                elseif ~root_contents(i).isdir
                    fprintf('  [FILE] %s\n', root_contents(i).name);
                end
            end
        else
            fprintf('  Directory does not exist!\n');
        end
        
        rethrow(ME);
    end
end