% Modified compute_mean_theory.m to save ODE results
% This script computes theoretical predictions and saves them for comparison

clear; clc; close all;

network_size = 'large';
stdp_type = 'sym';

% --- PORTABLE PATH SETUP ---
% Robustly find project root using startup.m (if running with project paths)
if ~isempty(which('startup'))
    % startup.m is typically at the project root
    project_root = fileparts(which('startup'));
else
    % Fallback: Assume this script is in src/core/ (or src/code/) and we need to go up 2 levels
    [script_dir, ~, ~] = fileparts(mfilename('fullpath'));
    project_root = fullfile(script_dir, '..', '..');
end

% Define output directory relative to project root
output_dir = fullfile(project_root, 'results', 'figures');

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end
% ---------------------------

% Load the existing theory data
theory_filename = sprintf('%s_%s_compute_mean_ode_results.mat', stdp_type, network_size);
theory_path = fullfile(output_dir, theory_filename);
load(theory_path, 'stdp_integrals', 'Conn_final', 'theory_rates', 'params_neuron', 'params_net', 'params_stdp', 'params_sim');

fprintf('Theory data loaded successfully from:\n%s\n', theory_path);

%% Load processed simulation data for initial conditions
% Load processed data to get mean initial weights across all seeds
processed_filename = sprintf('processed_network_weights_%s_%s.mat', network_size, stdp_type);
processed_path = fullfile(output_dir, processed_filename);

if exist(processed_path, 'file')
    load(processed_path, 'mean_weights', 'N_populations');
    fprintf('Processed simulation data loaded for initial conditions\n');
else
    error('Cannot find processed simulation file: %s', processed_path);
end

%% Compute the theoretical estimation
% Load the network size
N = params_net.N; NE = params_net.NE; NI = params_net.NI;
NA = params_net.NA; NO = params_net.NO; NB = params_net.NB; NU = params_net.NU;

% Load the firing rates as the target firing rates
target_E_rate_hz = params_stdp.rE_bar;
theory_rates.rE = target_E_rate_hz;
theory_rates.rA = target_E_rate_hz;
theory_rates.rO = target_E_rate_hz;
theory_rates.rB = target_E_rate_hz;
theory_rates.rU = target_E_rate_hz;

%% Set initial conditions for ODEs from mean simulation weights
% Use the mean initial weights (first time point) from all seeds
kk = 100;  % data point after fast weight change during starting period
initial_weights.wAA = mean_weights.wAA(kk)/(NA*NA);
initial_weights.wOA = mean_weights.wOA(kk)/(NO*NA);
initial_weights.wBA = mean_weights.wBA(kk)/(NB*NA);
initial_weights.wUA = mean_weights.wUA(kk)/(NU*NA);

initial_weights.wAO = mean_weights.wAO(kk)/(NA*NO); 
initial_weights.wOO = mean_weights.wOO(kk)/(NO*NO);
initial_weights.wBO = mean_weights.wBO(kk)/(NB*NO);
initial_weights.wUO = mean_weights.wUO(kk)/(NU*NO);

initial_weights.wAB = mean_weights.wAB(kk)/(NA*NB);
initial_weights.wOB = mean_weights.wOB(kk)/(NO*NB);
initial_weights.wBB = mean_weights.wBB(kk)/(NB*NB);
initial_weights.wUB = mean_weights.wUB(kk)/(NU*NB);

initial_weights.wAU = mean_weights.wAU(kk)/(NA*NU);
initial_weights.wOU = mean_weights.wOU(kk)/(NO*NU);
initial_weights.wBU = mean_weights.wBU(kk)/(NU*NB);
initial_weights.wUU = mean_weights.wUU(kk)/(NU*NU);

initial_weights.wAI = mean_weights.wAI(kk)/(NA*NI);
initial_weights.wOI = mean_weights.wOI(kk)/(NO*NI);
initial_weights.wBI = mean_weights.wBI(kk)/(NB*NI);
initial_weights.wUI = mean_weights.wUI(kk)/(NU*NI);

% Compute equilibrium E-I weights
[wAI_target, wOI_target, wBI_target, wUI_target] = compute_equilibrium_wEI_multi(initial_weights, theory_rates, target_E_rate_hz, params_neuron, params_net);
initial_weights.wAI = wAI_target; 
initial_weights.wOI = wOI_target; 
initial_weights.wBI = wBI_target; 
initial_weights.wUI = wUI_target; 

% Non plastic weights
initial_weights.wIE = mean(mean(Conn_final(NE+1:N, 1:NE)));
initial_weights.wII = mean(mean(Conn_final(NE+1:N, NE+1:N)));

%% Compute the theoretical weight dynamics
fprintf('Computing theoretical weight dynamics...\n');
ode_results = simulate_weight_dynamics_ode(initial_weights, theory_rates, stdp_integrals, params_net, params_stdp, params_sim);

%% Save ODE results
ode_save_filename = sprintf('ode_theory_results_%s_%s.mat', network_size, stdp_type);
ode_save_path = fullfile(output_dir, ode_save_filename);

save(ode_save_path, 'ode_results', 'initial_weights', 'theory_rates', ...
     'params_net', 'params_stdp', 'params_sim', 'network_size', 'stdp_type');

fprintf('ODE theory results saved to:\n%s\n', ode_save_path);
fprintf('Theory computation completed successfully!\n');