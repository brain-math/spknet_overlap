function results = run_network_simulation(Conn_initial, params_net, params_neuron, params_stdp, params_sim)
    % This function encapsulates the core simulation loop, calling the
    % modified C MEX function with simplified naming conventions.

    % Ensure params_net contains the new population definitions:
    % params_net.NA, params_net.NB, params_net.NO, params_net.NU, params_net.NI
    required_fields = {'NA', 'NB', 'NO', 'NU', 'NI'};
    for i = 1:length(required_fields)
        if ~isfield(params_net, required_fields{i})
            error('Population parameter params_net.%s is missing.', required_fields{i});
        end
    end

    % Combine parameters into the format expected by the C simulation core
    params_Conn_sim = [params_net.NA, params_net.NB, params_net.NO, params_net.NU, params_net.NI];
    params_time_sim = [params_sim.sim_time, params_sim.train_time, params_sim.dt];

    % Run simulation corresponding to different types of STDP rule
    tic;
    switch lower(params_stdp.rule_type)
        case 'sym'
            % Carefully order params_net_sim based on the C simulation function's expectation
            params_net_sim = [params_neuron.c, params_neuron.tau0, params_neuron.Vth, params_neuron.Vre, ...
                              params_neuron.E0, params_neuron.DeltaT, params_neuron.VT, params_neuron.ref, ...
                              params_neuron.tau_syn, params_neuron.mu_in, params_neuron.sigma, ...
                              params_neuron.sigma1, params_neuron.sigma2, ...
                              params_stdp.Fpot_new, params_stdp.Fdep_new, ...
                              params_stdp.tau_eSTDP, ... % Corresponds to tau_pot in C
                              params_stdp.tau_eSTDP, ... % Corresponds to tau_dep in C
                              params_stdp.tau_dep_shift, params_stdp.wmaxEE, ...
                              params_stdp.tau_I, params_stdp.FI, params_stdp.rE_bar, params_stdp.wmaxEI];
        
            fprintf('Starting network simulation with symmetric STDP...\n');
        
            % Call the modified C MEX function with simplified output variable names
            [V_trace, rate_pop_inst, rates_neuron_avg, I_check, spk_index, spk_time, ...
             avg_wAA, avg_wAB, avg_wAO, avg_wAU, ...
             avg_wBA, avg_wBB, avg_wBO, avg_wBU, ...
             avg_wOA, avg_wOB, avg_wOO, avg_wOU, ...
             avg_wUA, avg_wUB, avg_wUO, avg_wUU, ...
             avg_wAI, avg_wBI, avg_wOI, avg_wUI, ... % I -> E
             avg_wIA, avg_wIB, avg_wIO, avg_wIU, ... % E -> I
             Conn_output_flat] = netsim_sym_stdp(params_sim.seed, Conn_initial, ...
                                                          params_Conn_sim, params_time_sim, params_net_sim);

        case 'asym'    
            
            params_net_sim = [params_neuron.c, params_neuron.tau0, params_neuron.Vth, params_neuron.Vre, ...
                               params_neuron.E0, params_neuron.DeltaT, params_neuron.VT, params_neuron.ref, ...
                               params_neuron.tau_syn, params_neuron.mu_in, params_neuron.sigma, ...
                               params_neuron.sigma1, params_neuron.sigma2, ...
                               params_stdp.Fpot_old, params_stdp.Fdep_old, ...
                               params_stdp.tau_pot, params_stdp.tau_dep, ...
                               params_stdp.wmaxEE, ...
                               params_stdp.tau_I, params_stdp.FI, params_stdp.rE_bar, params_stdp.wmaxEI];
            
            fprintf('Starting network simulation with asymmetric STDP...\n');

            % Call the modified C MEX function with simplified output variable names
            [V_trace, rate_pop_inst, rates_neuron_avg, I_check, spk_index, spk_time, ...
             avg_wAA, avg_wAB, avg_wAO, avg_wAU, ...
             avg_wBA, avg_wBB, avg_wBO, avg_wBU, ...
             avg_wOA, avg_wOB, avg_wOO, avg_wOU, ...
             avg_wUA, avg_wUB, avg_wUO, avg_wUU, ...
             avg_wAI, avg_wBI, avg_wOI, avg_wUI, ... % I -> E
             avg_wIA, avg_wIB, avg_wIO, avg_wIU, ... % E -> I
             Conn_output_flat]  = netsim_asym_stdp(params_sim.seed, Conn_initial, ...
                                                  params_Conn_sim, params_time_sim, params_net_sim);

        otherwise
            error('Invalid rule_type. Use ''sym'' for symmetric or ''asym'' for asymmetric.');
    end 
    toc;
    fprintf('Simulation finished.\n');


    % Package results into a structure
    % results.V_trace = V_trace;
    % results.rate_pop_inst = rate_pop_inst; 
    results.rates_neuron_avg = rates_neuron_avg; 
    % results.I_check = I_check;

    first_zero_idx = find(spk_index == 0, 1);
    if ~isempty(first_zero_idx)
        valid_spikes_count = first_zero_idx - 1;
    else
        valid_spikes_count = length(spk_index); 
    end
    results.spk_index = spk_index(1:valid_spikes_count);
    results.spk_time = spk_time(1:valid_spikes_count);

    % Store average weights (sums from C) with simplified names
    results.avg_wAA = avg_wAA; results.avg_wAB = avg_wAB;
    results.avg_wAO = avg_wAO; results.avg_wAU = avg_wAU;
    results.avg_wBA = avg_wBA; results.avg_wBB = avg_wBB;
    results.avg_wBO = avg_wBO; results.avg_wBU = avg_wBU;
    results.avg_wOA = avg_wOA; results.avg_wOB = avg_wOB;
    results.avg_wOO = avg_wOO; results.avg_wOU = avg_wOU;
    results.avg_wUA = avg_wUA; results.avg_wUB = avg_wUB;
    results.avg_wUO = avg_wUO; results.avg_wUU = avg_wUU;
    
    results.avg_wAI = avg_wAI; results.avg_wBI = avg_wBI; % I->A, I->B
    results.avg_wOI = avg_wOI; results.avg_wUI = avg_wUI; % I->O, I->U
    
    results.avg_wIA = avg_wIA; results.avg_wIB = avg_wIB; % A->I, B->I
    results.avg_wIO = avg_wIO; results.avg_wIU = avg_wIU; % O->I, U->I

    N_total_neurons_matlab = params_net.NA + params_net.NB + params_net.NO + params_net.NU + params_net.NI;
    results.Conn_final = reshape(Conn_output_flat, [N_total_neurons_matlab, N_total_neurons_matlab]);

    results.params_net_config = params_net; 
    results.params_neuron_model = params_neuron;
    results.params_stdp_rules = params_stdp;
    results.params_simulation_ctrl = params_sim;
    results.params_Conn_sim_passed = params_Conn_sim; 
    results.params_net_sim_passed = params_net_sim;  
end
