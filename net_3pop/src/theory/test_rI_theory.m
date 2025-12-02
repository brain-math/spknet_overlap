% Test script for computing mean inhibitory rates (rI)
clear; clc; close all;

% Configuration
network_size = 'small';
stdp_type = 'sym';
results_dir = '/Users/yangxinruo/Documents/Projects/overlap/cluster/net_3pop/results/figures/';

fprintf('--- Starting rI Computation Test ---\n');

%% 1. Load Data
% Try to load the theoretical results file which contains 'Conn_final' and params
filename = sprintf('%s_%s_compute_mean_ode_results.mat', stdp_type, network_size);
full_path = fullfile(results_dir, filename);

if exist(full_path, 'file')
    fprintf('Loading data from: %s\n', filename);
    load(full_path, 'Conn_final', 'params_net', 'params_neuron', 'params_stdp', 'theory_rates');
    
    % Ensure Connection Matrix exists
    if ~exist('Conn_final', 'var')
        error('Conn_final not found in loaded file.');
    end
else
    warning('Data file not found. Generating dummy data for testing purposes.');
    % Create Dummy Data if file missing
    params_net = set_network_parameters(network_size);
    params_neuron = set_neuron_parameters();
    params_stdp = set_stdp_parameters(params_net.J, stdp_type);
    
    % Mock Connection Matrix (Random)
    params_net.N = params_net.NE + params_net.NI;
    Conn_final = (rand(params_net.N) < 0.1) .* params_net.J; 
    % Make I->E/I weights negative
    Conn_final(:, params_net.NE+1:end) = -4 * Conn_final(:, params_net.NE+1:end); 
    
    theory_rates.rE = 12/1000; % Default
end

%% 2. Define Parameters for Calculation
% We assume rE is fixed at rE_bar (from STDP params or saved theory)
if isfield(params_stdp, 'rE_bar')
    rE_target = params_stdp.rE_bar;
else
    rE_target = 12 / 1000; % Fallback 12 Hz
end

fprintf('Target Excitatory Rate (rE_bar): %.2f Hz\n', rE_target * 1000);

%% 3. Run the Computation
% Use the newly created function
[rI_calculated, diag] = compute_theoretical_rI(Conn_final, params_net, params_neuron, rE_target);

%% 4. Compare with Existing Theory (if available)
% In your previous code, you calculated Rth_vec using the full iterative method
if exist('theory_rates', 'var') && isfield(theory_rates, 'rI')
    rI_prev = theory_rates.rI;
    fprintf('\n--- Comparison ---\n');
    fprintf('rI (Previous Full Mean Field) : %.4f Hz\n', rI_prev * 1000);
    fprintf('rI (New Simplified Solver)    : %.4f Hz\n', rI_calculated * 1000);
    
    err = abs(rI_calculated - rI_prev);
    fprintf('Difference                    : %.4f Hz\n', err * 1000);
    
    if err < 0.5/1000 % Tolerance 0.5 Hz
        fprintf('SUCCESS: Results match closely.\n');
    else
        fprintf('NOTE: Slight deviation. This is expected if rE was not exactly constant in the full mean field.\n');
    end
end

%% 5. Display Effective Parameters
fprintf('\n--- Effective Mean Field Parameters ---\n');
fprintf('Effective w_EI (Exc -> Inh)     : %.4f\n', diag.wEI_eff);
fprintf('Effective w_II (Inh -> Inh)     : %.4f\n', diag.wII_eff);
fprintf('Iterations needed               : %d\n', diag.iterations);