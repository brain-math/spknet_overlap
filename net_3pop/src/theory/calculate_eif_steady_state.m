function [rate, V_mean] = calculate_eif_steady_state(mu_eff, sigma_eff, params_neuron)
    % Calculates steady state firing rate of EIF neuron
    % Input: effective mean input (mu_eff), effective std dev (sigma_eff), neuron params
    % Based on Jun21_2019_EIF_steady logic
    % Requires careful translation of the original function's parameters and logic
    E0 = params_neuron.E0; DeltaT = params_neuron.DeltaT; VT = params_neuron.VT;
    tau0 = params_neuron.tau0; Vth = params_neuron.Vth; Vre = params_neuron.Vre;
    ref = params_neuron.ref; c = params_neuron.c; % Assuming c=0
    dV = params_neuron.dV; Vlb = params_neuron.Vlb;

    params_th_internal = [E0, DeltaT, VT, tau0, Vth, Vre, ref, sigma_eff, c, dV, Vlb]; %

    % Call the core logic (assuming it's available as a sub-function or copied here)
    % [rate, V_mean] = EIF_steady_core_logic(mu_eff, params_th_internal);
    [rate, V_mean] = Jun21_2019_EIF_steady(mu_eff, params_th_internal);
end