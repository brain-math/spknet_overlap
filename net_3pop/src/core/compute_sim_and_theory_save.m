% Code performing simulation on the Midway3 cluster of U Chicgo.
% Simulate a spiking nerual network with symmetric/asymmetric STDP
% plasticity.
% Get different random seeds as input to generate different realizations of
% connection matrix and Guassian process.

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
fprintf('Results will be saved to: %s\n', output_dir);
% ---------------------------


% 1. Load Parameters
params_net = set_network_parameters(network_size);
params_neuron = set_neuron_parameters();
rng('shuffle'); % Uses current time as seed
params_sim = set_simulation_parameters(0, 1000, randi(1e7));
% Add sigma1, sigma2 needed for simulation run
params_neuron.sigma1 = 0.8; %
params_neuron.sigma2 = 0.8; %
params_stdp = set_stdp_parameters(params_net.J, stdp_type); % Pass J

% 2. Setup Network
params_net.seed = 0; % Use simulation seed for consistency
Conn_initial = generate_connection_matrix(params_net);

% 3. Run Simulation
sim_results = run_network_simulation(Conn_initial, params_net, params_neuron, params_stdp, params_sim);

% 4. Basic Analysis
analysis_results = calculate_firing_rates(sim_results);
% plot_weight_evolution(sim_results);
% plot_spike_raster(sim_results); % Assuming this function exists in analysis/
% ... other analysis calls ...

% --- SAVE SIMULATION RESULTS ---
sim_filename = sprintf('sim_results_%s_%s_seed%d.mat', stdp_type, network_size, params_sim.seed);
sim_full_path = fullfile(output_dir, sim_filename);
save(sim_full_path, 'sim_results', 'analysis_results', 'params_net', 'params_sim', 'params_neuron', 'params_stdp');
fprintf('Simulation results saved to:\n%s\n', sim_full_path);

%% compute the theoretical estimation
% --- Option 1: Use final state from a simulation ---
Conn_final = sim_results.Conn_final;

N = params_net.N; NE = params_net.NE; NI = params_net.NI;
NA = params_net.NA; NO = params_net.NO; NB = params_net.NB; NU = params_net.NU;

% --- Option 2: Define parameters directly (if not loading sim) ---
% params_net = set_network_parameters();
% ... load all other params ...
% Conn_final = generate_connection_matrix(params_net, params_stdp); % Or load a specific matrix

% 1. Calculate Theoretical Mean-Field Rates (using final Conn matrix)
Rth_vec = calculate_mean_field_rates(Conn_final, params_neuron, N);
theory_rates.rE = mean(Rth_vec(1:NE));
theory_rates.rI = mean(Rth_vec(NE+1:N));
theory_rates.rA = mean(Rth_vec(1:NA));
theory_rates.rO = mean(Rth_vec(NA+1:NA+NO));
theory_rates.rB = mean(Rth_vec(NA+NO+1:NA+NO+NB)); % Check indices for B
theory_rates.rU = mean(Rth_vec(NA+NO+NB+1:NE)); % Check indices for B

% figure
% plot(analysis_results.each_neuron_rate, Rth_vec*1e3,'.');
% hold on
% plot(xlim, xlim, 'k--', 'LineWidth', 1);
% hold off;
% close;

%%
% 2. Calculate Modulations and Autocorrelations (using theoretical rates and Conn)
% Only compute the mean (using theoretical rates and Conn)
[At, Asigma, Ct0, freq, time] = calculate_eif_modulation_mean(Rth_vec, Conn_final, params_neuron, params_net); % Needs refactoring

% % Compute the inidivdual modulations
% [At, Asigma, Ct0, freq, time] = calculate_eif_modulation(Rth_vec, Conn_final, params_neuron); % Needs refactoring

%%
% 3. Calculate STDP Integrals
Ft = 1./(params_neuron.tau_syn*(2*pi*freq*1i + 1/params_neuron.tau_syn)); % Synaptic filter
% calculate stdp from mean of modulations directly
stdp_integrals = calculate_stdp_integrals_from_mean(At, Ct0, Ft, params_neuron, params_stdp);

%%
% 4. Simulate Weight ODEs
% Set initial conditions for ODEs (e.g., from start of simulation or theory)
initial_weights.wAA = sim_results.avg_wAA(1)/(NA*NA); % Crude example, use average from sim start maybe?
initial_weights.wOA = sim_results.avg_wOA(1)/(NO*NA);
initial_weights.wBA = sim_results.avg_wBA(1)/(NB*NA);
initial_weights.wUA = sim_results.avg_wUA(1)/(NU*NA);

initial_weights.wAO = sim_results.avg_wAO(1)/(NA*NO); 
initial_weights.wOO = sim_results.avg_wOO(1)/(NO*NO);
initial_weights.wBO = sim_results.avg_wBO(1)/(NB*NO);
initial_weights.wUO = sim_results.avg_wUO(1)/(NU*NO);

initial_weights.wAB = sim_results.avg_wAB(1)/(NA*NB); % Crude example, use average from sim start maybe?
initial_weights.wOB = sim_results.avg_wOB(1)/(NO*NB);
initial_weights.wBB = sim_results.avg_wBB(1)/(NB*NB);
initial_weights.wUB = sim_results.avg_wUB(1)/(NU*NB);

initial_weights.wAU = sim_results.avg_wAU(1)/(NA*NU); % Crude example, use average from sim start maybe?
initial_weights.wOU = sim_results.avg_wOU(1)/(NO*NU);
initial_weights.wBU = sim_results.avg_wBU(1)/(NB*NU);
initial_weights.wUU = sim_results.avg_wUU(1)/(NU*NU);

initial_weights.wAI = sim_results.avg_wAI(1)/(NA*NI);
initial_weights.wOI = sim_results.avg_wOI(1)/(NO*NI);
initial_weights.wBI = sim_results.avg_wBI(1)/(NB*NI);
initial_weights.wUI = sim_results.avg_wUI(1)/(NU*NI);

% Need initial pAI, pOI - perhaps from compute_equilibrium_wEI or early sim values
target_E_rate_hz = params_stdp.rE_bar;
[wAI_target, wOI_target, wBI_target, wUI_target] = compute_equilibrium_wEI_multi(initial_weights, theory_rates, target_E_rate_hz, params_neuron, params_net);
initial_weights.wAI = wAI_target; initial_weights.wOI = wOI_target; 
initial_weights.wBI = wBI_target; initial_weights.wUI = wUI_target; 

% Non plastic weights
initial_weights.wIE = mean(mean(Conn_final(NE+1:N, 1:NE))); % Example
initial_weights.wII = mean(mean(Conn_final(NE+1:N, NE+1:N))); % Example

% Compute the theoretical estimation of the weight dynamics 
fprintf('Computing theoretical weight dynamics (ODE)...\n');
ode_results = simulate_weight_dynamics_ode(initial_weights, theory_rates, stdp_integrals, params_net, params_stdp, params_sim);

% --- SAVE ODE RESULTS ---
ode_filename = sprintf('ode_theory_results_%s_%s_seed%d.mat', stdp_type, network_size, params_sim.seed);
ode_full_path = fullfile(output_dir, ode_filename);
save(ode_full_path, 'ode_results', 'initial_weights', 'theory_rates', ...
     'params_net', 'params_stdp', 'params_sim', 'stdp_integrals', 'network_size', 'stdp_type');

fprintf('ODE theory results saved to:\n%s\n', ode_full_path);

%% 
% 5. Compare ODE results with Simulation Weight Evolution
plot_theory_vs_sim(sim_results, ode_results, params_net, params_sim);

fprintf('Computation complete. All results saved.\n');
