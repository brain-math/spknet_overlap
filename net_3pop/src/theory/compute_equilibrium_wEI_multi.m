function [wAI_target, wOI_target, wBI_target, wUI_target] = compute_equilibrium_wEI_multi(initial_weights, theory_rates, target_E_rate_hz, params_neuron, params_net)
% Computes target inhibitory weights for multiple excitatory populations (A, O, B, U)
% to achieve the target firing rate for each population
%
% Args:
%   initial_weights (struct): Structure containing all synaptic weights with fields:
%                            wAA, wOA, wBA, wUA, wAO, wOO, wBO, wUO, etc.
%   theory_rates (struct): Structure containing firing rates with fields:
%                         rA, rO, rB, rU, rI (in Hz)
%   target_E_rate_hz (scalar): Target firing rate for all excitatory populations
%   params_neuron (struct): Neuron parameters for EIF calculation
%   params_net (struct): Network parameters with NA, NO, NB, NU, NI
%
% Returns:
%   wAI_target (scalar): Target inhibitory weight I -> A
%   wOI_target (scalar): Target inhibitory weight I -> O  
%   wBI_target (scalar): Target inhibitory weight I -> B
%   wUI_target (scalar): Target inhibitory weight I -> U

fprintf('Computing equilibrium I->E weights for 4 populations (A,O,B,U) with target rate %.2f Hz...\n', target_E_rate_hz);

% Ensure the EIF steady state calculator is accessible
if ~exist('calculate_eif_steady_state', 'file')
    error('compute_equilibrium_wEI_multi: Missing function calculate_eif_steady_state.m. Please ensure it is in the path.');
end

% Extract network parameters (number of neurons in each population)
NA = params_net.NA;
NO = params_net.NO;
NB = params_net.NB;
NU = params_net.NU;
NI = params_net.NI;

% Define weight bounds for inhibitory connections
weight_bounds = [-abs(params_net.g * params_net.J) * 10, 0];

% --- Compute excitatory inputs to each population ---
% Based on your code structure, the excitatory inputs are:
exc_input_to_A = NA * initial_weights.wAA * theory_rates.rA + ...
                 NO * initial_weights.wAO * theory_rates.rO + ...
                 NB * initial_weights.wAB * theory_rates.rB + ...
                 NU * initial_weights.wAU * theory_rates.rU;

exc_input_to_O = NA * initial_weights.wOA * theory_rates.rA + ...
                 NO * initial_weights.wOO * theory_rates.rO + ...
                 NB * initial_weights.wOB * theory_rates.rB + ...
                 NU * initial_weights.wOU * theory_rates.rU;

exc_input_to_B = NA * initial_weights.wBA * theory_rates.rA + ...
                 NO * initial_weights.wBO * theory_rates.rO + ...
                 NB * initial_weights.wBB * theory_rates.rB + ...
                 NU * initial_weights.wBU * theory_rates.rU;

exc_input_to_U = NA * initial_weights.wUA * theory_rates.rA + ...
                 NO * initial_weights.wUO * theory_rates.rO + ...
                 NB * initial_weights.wUB * theory_rates.rB + ...
                 NU * initial_weights.wUU * theory_rates.rU;

% Set up theory_results structure for each population
theory_results_A = struct();
theory_results_A.exc_input = exc_input_to_A;
theory_results_A.rI = theory_rates.rI;

theory_results_O = struct();
theory_results_O.exc_input = exc_input_to_O;
theory_results_O.rI = theory_rates.rI;

theory_results_B = struct();
theory_results_B.exc_input = exc_input_to_B;
theory_results_B.rI = theory_rates.rI;

theory_results_U = struct();
theory_results_U.exc_input = exc_input_to_U;
theory_results_U.rI = theory_rates.rI;

% --- Compute target inhibitory weights for each population ---

% Population A
fprintf('  Calculating target I->A weight...\n');
eval_func_A = @(wEI) compute_population_rate(wEI, theory_results_A, params_net, params_neuron);
wAI_target = find_weight_by_bisection(target_E_rate_hz, weight_bounds, eval_func_A);
final_rateA = eval_func_A(wAI_target);
fprintf('    Target I->A weight = %.6f, resulting A rate = %.2f Hz\n', wAI_target, final_rateA * 1e3);

% Population O
fprintf('  Calculating target I->O weight...\n');
eval_func_O = @(wEI) compute_population_rate(wEI, theory_results_O, params_net, params_neuron);
wOI_target = find_weight_by_bisection(target_E_rate_hz, weight_bounds, eval_func_O);
final_rateO = eval_func_O(wOI_target);
fprintf('    Target I->O weight = %.6f, resulting O rate = %.2f Hz\n', wOI_target, final_rateO * 1e3);

% Population B
fprintf('  Calculating target I->B weight...\n');
eval_func_B = @(wEI) compute_population_rate(wEI, theory_results_B, params_net, params_neuron);
wBI_target = find_weight_by_bisection(target_E_rate_hz, weight_bounds, eval_func_B);
final_rateB = eval_func_B(wBI_target);
fprintf('    Target I->B weight = %.6f, resulting B rate = %.2f Hz\n', wBI_target, final_rateB * 1e3);

% Population U
fprintf('  Calculating target I->U weight...\n');
eval_func_U = @(wEI) compute_population_rate(wEI, theory_results_U, params_net, params_neuron);
wUI_target = find_weight_by_bisection(target_E_rate_hz, weight_bounds, eval_func_U);
final_rateU = eval_func_U(wUI_target);
fprintf('    Target I->U weight = %.6f, resulting U rate = %.2f Hz\n', wUI_target, final_rateU * 1e3);

fprintf('Multi-population equilibrium I->E weights computation finished.\n');
end

% Alternative version that returns weights in a structure (more flexible)
function target_weights = compute_equilibrium_wEI_multi_struct(initial_weights, theory_rates, target_E_rate_hz, params_neuron, params_net)
% Same functionality as above but returns results in a structure
% This might be more convenient for some use cases

[wAI, wOI, wBI, wUI] = compute_equilibrium_wEI_multi(initial_weights, theory_rates, target_E_rate_hz, params_neuron, params_net);

target_weights = struct();
target_weights.wAI = wAI;
target_weights.wOI = wOI;
target_weights.wBI = wBI;
target_weights.wUI = wUI;
end

