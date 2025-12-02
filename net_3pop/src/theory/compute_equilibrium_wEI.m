function [w_IA_target, w_IO_target] = compute_equilibrium_wEI(cfg_weights, cfg_rates, target_E_rate_hz, params_neuron, params_net)
% Computes target inhibitory weights for multiple excitatory populations
% This is the original interface, now implemented using the modular functions above

fprintf('Computing equilibrium I->A and I->O weights for target E rate (%.2f Hz)...\n', target_E_rate_hz);

% Ensure the EIF steady state calculator is accessible
if ~exist('calculate_eif_steady_state', 'file')
    error('compute_equilibrium_wEI: Missing function calculate_eif_steady_state.m. Please ensure it is in the path.');
end

% Network parameters
NC = params_net.NC;
NO = params_net.NO;
NI = params_net.NI;
tau0 = params_neuron.tau0;
sigma_eff_E = params_neuron.sigma;

% Define weight bounds
weight_bounds = [-abs(params_net.g * params_net.J) * 10, 0];

% --- Compute w_IA_target ---
fprintf('  Calculating target I->A weight...\n');

% Pre-compute excitatory input to population A
exc_input_to_A = NC * cfg_weights.wAA * cfg_rates.rA + ...
                 NO * cfg_weights.wAO * cfg_rates.rO + ...
                 NC * cfg_weights.wBA * cfg_rates.rB;

% Set up parameters for population A
pop_A_params = struct();
pop_A_params.exc_input = exc_input_to_A;
pop_A_params.NI = NI;
pop_A_params.rI = cfg_rates.rI;
pop_A_params.tau0 = tau0;
pop_A_params.sigma_eff = sigma_eff_E;
pop_A_params.params_neuron = params_neuron;

% Create evaluation function for population A
eval_func_A = @(w_EI) compute_population_rate(w_EI, pop_A_params);

% Find target weight using bisection
w_IA_target = find_weight_by_bisection(target_E_rate_hz, weight_bounds, eval_func_A);

% Verify result
final_rateA = eval_func_A(w_IA_target);
fprintf('    Target I->A weight = %.4f, resulting A rate = %.2f Hz\n', w_IA_target, final_rateA);

% --- Compute w_IO_target ---
fprintf('  Calculating target I->O weight...\n');

% Pre-compute excitatory input to population O
exc_input_to_O = NC * cfg_weights.wAO * cfg_rates.rA + ...
                 NO * cfg_weights.wOO * cfg_rates.rO + ...
                 NC * cfg_weights.wBO * cfg_rates.rB;

% Set up parameters for population O
pop_O_params = struct();
pop_O_params.exc_input = exc_input_to_O;
pop_O_params.NI = NI;
pop_O_params.rI = cfg_rates.rI;
pop_O_params.tau0 = tau0;
pop_O_params.sigma_eff = sigma_eff_E;
pop_O_params.params_neuron = params_neuron;

% Create evaluation function for population O
eval_func_O = @(w_EI) compute_population_rate(w_EI, pop_O_params);

% Find target weight using bisection
w_IO_target = find_weight_by_bisection(target_E_rate_hz, weight_bounds, eval_func_O);

% Verify result
final_rateO = eval_func_O(w_IO_target);
fprintf('    Target I->O weight = %.4f, resulting O rate = %.2f Hz\n', w_IO_target, final_rateO);

fprintf('Equilibrium I->E weights computation finished.\n');
end