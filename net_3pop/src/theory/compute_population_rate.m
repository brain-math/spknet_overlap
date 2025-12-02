function rate_khz = compute_population_rate(wEI, theory_results, params_net, params_neuron)
% Computes the firing rate of a population given the inhibitory weight
%
% Args:
%   weight_EI (scalar): Inhibitory weight (I -> target population)
%   population_params (struct): Parameters for this population with fields:
%     - exc_input: Pre-computed excitatory input contribution
%     - NI: Number of inhibitory neurons
%     - rI: Inhibitory firing rate (Hz)
%     - tau0: Membrane time constant
%     - sigma_eff: Effective noise level
%     - params_neuron: Neuron parameters for EIF calculation
%
% Returns:
%   rate_hz (scalar): Firing rate in Hz

total_mean_input = params_neuron.tau0 * ...
    (theory_results.exc_input + params_net.NI * wEI * theory_results.rI);

[rate_khz, ~] = calculate_eif_steady_state(total_mean_input, params_neuron.sigma, params_neuron);
% rate_hz = rate_khz * 1e3; % Convert from kHz to Hz
end