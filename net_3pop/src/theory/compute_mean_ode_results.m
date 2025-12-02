function mean_ode_results = compute_mean_ode_results(initial_weights, theory_rates, stdp_integrals, params_net, params_stdp, params_sim)%% plot the theoretical results

% Need initial pAI, pOI - perhaps from compute_equilibrium_wEI or early sim values
target_E_rate_hz = params_stdp.rE_bar;
[wAI_target, wOI_target, wBI_target, wUI_target] = compute_equilibrium_wEI_multi(initial_weights, theory_rates, target_E_rate_hz, params_neuron, params_net);
initial_weights.wAI = wAI_target; initial_weights.wOI = wOI_target; 
initial_weights.wBI = wBI_target; initial_weights.wUI = wUI_target; 
% Non plastic weights
initial_weights.wIE = mean(mean(Conn_final(NE+1:N, 1:NE))); % Example
initial_weights.wII = mean(mean(Conn_final(NE+1:N, NE+1:N))); % Example

% Compute the theoretical estimation of the weight dynamics 
% ode_results = simulate_weight_dynamics_ode(initial_weights, theory_rates, stdp_integrals, params_net, params_stdp, params_sim);

% test the motifs
mean_ode_results = simulate_weight_dynamics_ode(initial_weights, theory_rates, stdp_integrals, params_net, params_stdp, params_sim);

end
