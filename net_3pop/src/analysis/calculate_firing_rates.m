function analysis_results = calculate_firing_rates(results)
    % Calculates individual and population average firing rates
    % using the new network configuration.

    % Extract population sizes from the results structure
    NA = results.params_net_config.NA;
    NB = results.params_net_config.NB;
    NO = results.params_net_config.NO; % Overlap population
    NU = results.params_net_config.NU; % Unassigned population
    NI = results.params_net_config.NI;

    NE_total = NA + NB + NO + NU; % Total excitatory neurons
    N_total = NE_total + NI;      % Grand total neurons

    sim_duration_sec = results.params_simulation_ctrl.sim_time / 1000;

    % Calculate firing rate for each neuron
    analysis_results.each_neuron_rate = zeros(N_total, 1);
    if sim_duration_sec > 0
        for k = 1:N_total
            analysis_results.each_neuron_rate(k) = sum(results.spk_index == k) / sim_duration_sec; % Hz
        end
    end

    % --- Overall Excitatory and Inhibitory Mean Rates ---
    if NE_total > 0
        analysis_results.mean_rate_E_total = mean(analysis_results.each_neuron_rate(1:NE_total));
    else
        analysis_results.mean_rate_E_total = 0;
    end

    if NI > 0
        analysis_results.mean_rate_I_total = mean(analysis_results.each_neuron_rate(NE_total+1:N_total));
    else
        analysis_results.mean_rate_I_total = 0;
    end

    if N_total > 0
        analysis_results.mean_rate_all = mean(analysis_results.each_neuron_rate);
    else
        analysis_results.mean_rate_all = 0;
    end

    fprintf('Mean Rates: Total E=%.2f Hz, Total I=%.2f Hz, All Network=%.2f Hz\n', ...
            analysis_results.mean_rate_E_total, analysis_results.mean_rate_I_total, analysis_results.mean_rate_all);

    % --- Mean Rates for Specific Excitatory Populations ---
    % Population A (exclusive)
    if NA > 0
        analysis_results.mean_rate_popA = mean(analysis_results.each_neuron_rate(1:NA));
        fprintf('  Mean Rate Pop A (exclusive): %.2f Hz\n', analysis_results.mean_rate_popA);
    else
        analysis_results.mean_rate_popA = 0;
    end

    % Population B (exclusive)
    popB_start_idx = NA + 1;
    popB_end_idx = NA + NB;
    if NB > 0
        analysis_results.mean_rate_popB = mean(analysis_results.each_neuron_rate(popB_start_idx:popB_end_idx));
        fprintf('  Mean Rate Pop B (exclusive): %.2f Hz\n', analysis_results.mean_rate_popB);
    else
        analysis_results.mean_rate_popB = 0;
    end

    % Population O (overlap)
    popO_start_idx = NA + NB + 1;
    popO_end_idx = NA + NB + NO;
    if NO > 0
        analysis_results.mean_rate_popO = mean(analysis_results.each_neuron_rate(popO_start_idx:popO_end_idx));
        fprintf('  Mean Rate Pop O (overlap): %.2f Hz\n', analysis_results.mean_rate_popO);
    else
        analysis_results.mean_rate_popO = 0;
    end
    
    % Population U (unassigned)
    popU_start_idx = NA + NB + NO + 1;
    popU_end_idx = NE_total; % NA + NB + NO + NU
    if NU > 0
        analysis_results.mean_rate_popU = mean(analysis_results.each_neuron_rate(popU_start_idx:popU_end_idx));
        fprintf('  Mean Rate Pop U (unassigned): %.2f Hz\n', analysis_results.mean_rate_popU);
    else
        analysis_results.mean_rate_popU = 0;
    end

    % Store population indices for reference
    analysis_results.pop_indices.A = [1, NA];
    analysis_results.pop_indices.B = [popB_start_idx, popB_end_idx];
    analysis_results.pop_indices.O = [popO_start_idx, popO_end_idx];
    analysis_results.pop_indices.U = [popU_start_idx, popU_end_idx];
    analysis_results.pop_indices.I = [NE_total + 1, N_total];
    analysis_results.pop_indices.E_total = [1, NE_total];
    
end


% function analysis_results = calculate_firing_rates(results)
%     % Calculates individual and population average firing rates
%     N = results.params_net.N;
%     NE = results.params_net.NE;
%     sim_duration_sec = results.params_sim.sim_time / 1000;
% 
%     analysis_results.eachRate = zeros(N, 1);
%     for k = 1:N
%         analysis_results.eachRate(k) = sum(results.spk_index == k) / sim_duration_sec; %
%     end
% 
%     analysis_results.meanRateE = mean(analysis_results.eachRate(1:NE)); %
%     analysis_results.meanRateI = mean(analysis_results.eachRate(NE+1:N)); %
%     analysis_results.meanRateAll = mean(analysis_results.eachRate); %
% 
%     fprintf('Mean Rates: E=%.2f Hz, I=%.2f Hz, All=%.2f Hz\n', ...
%             analysis_results.meanRateE, analysis_results.meanRateI, analysis_results.meanRateAll);
% end