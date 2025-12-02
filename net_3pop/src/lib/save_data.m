function save_data(output_filename, sim_results, analysis_results, varargin)
% SAVE_DATA Save simulation and analysis results with metadata
%
% Usage:
%   save_data(output_filename, sim_results, analysis_results)
%   save_data(output_filename, sim_results, analysis_results, params_net, params_neuron, params_stdp, params_sim)
%   save_data(..., 'compress', true)
%   save_data(..., 'save_conn_final', true)
%
% Inputs:
%   output_filename - Full path where to save the .mat file
%   sim_results     - Structure containing simulation results
%   analysis_results - Structure containing analysis results
%   varargin        - Optional parameters (params_net, params_neuron, params_stdp, params_sim)
%                   - Name-value pairs: 'compress', true/false
%                                    'save_conn_final', true/false (default: false)
%
% The function automatically creates the output directory if it doesn't exist
% and adds timestamp and version information to the saved file.

    % Parse optional inputs
    p = inputParser;
    addRequired(p, 'output_filename', @ischar);
    addRequired(p, 'sim_results', @isstruct);
    addRequired(p, 'analysis_results', @isstruct);
    addOptional(p, 'params_net', [], @isstruct);
    addOptional(p, 'params_neuron', [], @isstruct);
    addOptional(p, 'params_stdp', [], @isstruct);
    addOptional(p, 'params_sim', [], @isstruct);
    addParameter(p, 'compress', false, @islogical);
    addParameter(p, 'save_conn_final', false, @islogical);
    
    parse(p, output_filename, sim_results, analysis_results, varargin{:});
    
    % Extract parsed inputs
    params_net = p.Results.params_net;
    params_neuron = p.Results.params_neuron;
    params_stdp = p.Results.params_stdp;
    params_sim = p.Results.params_sim;
    compress_flag = p.Results.compress;
    save_conn_final = p.Results.save_conn_final;
    
    try
        % Create output directory if it doesn't exist
        output_dir = fileparts(output_filename);
        if ~exist(output_dir, 'dir')
            mkdir(output_dir);
            fprintf('Created output directory: %s\n', output_dir);
        end
        
        % Prepare metadata
        metadata = struct();
        metadata.timestamp = datetime('now');
        metadata.matlab_version = version;
        metadata.hostname = getenv('COMPUTERNAME'); % Windows
        if isempty(metadata.hostname)
            metadata.hostname = getenv('HOSTNAME'); % Unix/Linux
        end
        metadata.save_date = datestr(now);
        
        % Prepare data structure for saving
        save_struct = struct();
        
        % Handle sim_results - exclude Conn_final by default
        if save_conn_final
            save_struct.sim_results = sim_results;
        else
            % Copy sim_results but exclude Conn_final
            save_struct.sim_results = sim_results;
            if isfield(sim_results, 'Conn_final')
                save_struct.sim_results = rmfield(save_struct.sim_results, 'Conn_final');
                conn_final_excluded = true;
            else
                conn_final_excluded = false;
            end
        end
        
        save_struct.analysis_results = analysis_results;
        save_struct.metadata = metadata;
        
        % Add parameters if provided
        if ~isempty(params_net)
            save_struct.params_net = params_net;
        end
        if ~isempty(params_neuron)
            save_struct.params_neuron = params_neuron;
        end
        if ~isempty(params_stdp)
            save_struct.params_stdp = params_stdp;
        end
        if ~isempty(params_sim)
            save_struct.params_sim = params_sim;
        end
        
        % Save with appropriate compression
        if compress_flag
            save(output_filename, '-struct', 'save_struct', '-v7.3', '-nocompression');
        else
            save(output_filename, '-struct', 'save_struct', '-v7.3');
        end
        
        % Display save information
        file_info = dir(output_filename);
        file_size_mb = file_info.bytes / (1024^2);
        
        fprintf('✓ Data saved successfully!\n');
        fprintf('  File: %s\n', output_filename);
        fprintf('  Size: %.2f MB\n', file_size_mb);
        fprintf('  Timestamp: %s\n', char(metadata.timestamp));
        
        % Display what was saved
        fprintf('  Contents:\n');
        if save_conn_final
            fprintf('    - sim_results (including Conn_final)\n');
        else
            fprintf('    - sim_results');
            if exist('conn_final_excluded', 'var') && conn_final_excluded
                fprintf(' (Conn_final excluded - %.1f MB saved)\n', ...
                    numel(sim_results.Conn_final) * 8 / (1024^2)); % Assuming double precision
            else
                fprintf('\n');
            end
        end
        fprintf('    - analysis_results\n');
        fprintf('    - metadata\n');
        if ~isempty(params_net), fprintf('    - params_net\n'); end
        if ~isempty(params_neuron), fprintf('    - params_neuron\n'); end
        if ~isempty(params_stdp), fprintf('    - params_stdp\n'); end
        if ~isempty(params_sim), fprintf('    - params_sim\n'); end
        
    catch ME
        fprintf('Error saving data to %s\n', output_filename);
        fprintf('Error message: %s\n', ME.message);
        rethrow(ME);
    end
end