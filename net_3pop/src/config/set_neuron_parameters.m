function params_neuron = set_neuron_parameters()
    % Defines LIF/EIF neuron model parameters
    params_neuron.c = 0;
    params_neuron.tau0 = 20;
    params_neuron.Vth = 20;
    params_neuron.Vre = -60;
    params_neuron.E0 = -55;
    params_neuron.DeltaT = 3;
    params_neuron.VT = -53;
    params_neuron.ref = 1.0;
    params_neuron.tau_syn = 5;
    params_neuron.mu_in = 0;
    params_neuron.sigma = 4; % Base noise sigma
    % ... add Vlb, dV for theoretical calculations if needed
    params_neuron.dV = 1/100;
    params_neuron.Vlb = -100;
end