function plot_weight_evolution(results)
    % Plots the evolution of average synaptic weights for the new network.

    % Extract population sizes
    NA = results.params_net_config.NA;
    NB = results.params_net_config.NB;
    NO_pop = results.params_net_config.NO; % Renamed to avoid conflict with namespace if NO is a function
    NU = results.params_net_config.NU;
    NI = results.params_net_config.NI;
    NE_total = NA + NB + NO_pop + NU;

    % Time axis for weight evolution plots
    num_weight_points = length(results.avg_wAA); % Assuming all avg_w* arrays have the same length
    % dt_w is the interval in simulation steps at which weights were stored (e.g., 400 steps)
    % This information isn't directly in results, but can be inferred if needed or set manually.
    % Assuming dt_w from C-code was 400 and results.params_simulation_ctrl.dt is sim dt.
    % dt_weights_ms = 400 * results.params_simulation_ctrl.dt; 
    % A simpler way if sim_time is total duration of weight recording:
    time_axis_weights = linspace(0, results.params_simulation_ctrl.sim_time, num_weight_points-1);
    
    % --- Normalize average weights (sums from C) ---
    % These normalizations give the average strength per potential synapse.
    % Handle division by zero if a population has zero neurons.
    
    % E-E Weights
    wAA = results.avg_wAA(1:end-1) / (NA*NA + eps); % Add eps to avoid NaN if NA is 0
    wAB = results.avg_wAB(1:end-1) / (NA*NB + eps);
    wAO = results.avg_wAO(1:end-1) / (NA*NO_pop + eps);
    wAU = results.avg_wAU(1:end-1) / (NA*NU + eps);

    wBA = results.avg_wBA(1:end-1) / (NB*NA + eps);
    wBB = results.avg_wBB(1:end-1) / (NB*NB + eps);
    wBO = results.avg_wBO(1:end-1) / (NB*NO_pop + eps);
    wBU = results.avg_wBU(1:end-1) / (NB*NU + eps);

    wOA = results.avg_wOA(1:end-1) / (NO_pop*NA + eps);
    wOB = results.avg_wOB(1:end-1) / (NO_pop*NB + eps);
    wOO = results.avg_wOO(1:end-1) / (NO_pop*NO_pop + eps);
    wOU = results.avg_wOU(1:end-1) / (NO_pop*NU + eps);

    wUA = results.avg_wUA(1:end-1) / (NU*NA + eps);
    wUB = results.avg_wUB(1:end-1) / (NU*NB + eps);
    wUO = results.avg_wUO(1:end-1) / (NU*NO_pop + eps);
    wUU = results.avg_wUU(1:end-1) / (NU*NU + eps);

    % E-I Weights
    wAI = results.avg_wAI(1:end-1) / (NA*NI + eps);
    wBI = results.avg_wBI(1:end-1) / (NB*NI + eps);
    wOI = results.avg_wOI(1:end-1) / (NO_pop*NI + eps);
    wUI = results.avg_wUI(1:end-1) / (NU*NI + eps);

    % I-E Weights
    wIA = results.avg_wIA(1:end-1) / (NI*NA + eps);
    wIB = results.avg_wIB(1:end-1) / (NI*NB + eps);
    wIO = results.avg_wIO(1:end-1) / (NI*NO_pop + eps);
    wIU = results.avg_wIU(1:end-1) / (NI*NU + eps);

    % --- Plotting ---
    % Example: Plotting a selection of E-E weights (4x4 grid)
    figure('Name', 'E-E Average Weight Evolution');
    sgtitle('Excitatory-to-Excitatory Average Weights');

    subplot(4,4,1); plot(time_axis_weights, wAA); ylabel('wAA'); title('A->A');
    subplot(4,4,2); plot(time_axis_weights, wAO); ylabel('wAO'); title('O->A');
    subplot(4,4,3); plot(time_axis_weights, wAB); ylabel('wAB'); title('B->A');
    subplot(4,4,4); plot(time_axis_weights, wAU); ylabel('wAU'); title('U->A');

    subplot(4,4,5); plot(time_axis_weights, wOA); ylabel('wOA'); title('A->O');
    subplot(4,4,6); plot(time_axis_weights, wOO); ylabel('wOO'); title('O->O');
    subplot(4,4,7); plot(time_axis_weights, wOB); ylabel('wOB'); title('B->O');
    subplot(4,4,8); plot(time_axis_weights, wOU); ylabel('wOU'); title('U->O');

    subplot(4,4,9); plot(time_axis_weights, wBA); ylabel('wBA'); title('A->B');
    subplot(4,4,10); plot(time_axis_weights, wBO); ylabel('wBO'); title('O->B');
    subplot(4,4,11); plot(time_axis_weights, wBB); ylabel('wBB'); title('B->B');
    subplot(4,4,12); plot(time_axis_weights, wBU); ylabel('wBU'); title('U->B');
    
    subplot(4,4,13); plot(time_axis_weights, wUA); ylabel('wUA'); title('A->U');
    subplot(4,4,14); plot(time_axis_weights, wUO); ylabel('wUO'); title('O->U');
    subplot(4,4,15); plot(time_axis_weights, wUB); ylabel('wUB'); title('B->U');
    subplot(4,4,16); plot(time_axis_weights, wUU); ylabel('wUU'); title('U->U');
    
    xlabel('Time (ms)');

    % Example: Plotting E-I and I-E weights (2x4 grid)
    figure('Name', 'E-I & I-E Average Weight Evolution');
    sgtitle('Excitatory-Inhibitory Average Weights');

    % E-I
    subplot(2,4,1); plot(time_axis_weights, wAI); ylabel('wAI'); title('I->A');
    subplot(2,4,2); plot(time_axis_weights, wBI); ylabel('wBI'); title('I->B');
    subplot(2,4,3); plot(time_axis_weights, wOI); ylabel('wOI'); title('I->O');
    subplot(2,4,4); plot(time_axis_weights, wUI); ylabel('wUI'); title('I->U');

    % I-E
    subplot(2,4,5); plot(time_axis_weights, wIA); ylabel('wIA'); title('A->I');
    subplot(2,4,6); plot(time_axis_weights, wIB); ylabel('wIB'); title('B->I');
    subplot(2,4,7); plot(time_axis_weights, wIO); ylabel('wIO'); title('O->I');
    subplot(2,4,8); plot(time_axis_weights, wIU); ylabel('wIU'); title('U->I');
    
    xlabel('Time (ms)');

    % You can add more figures or subplots if needed for other combinations
    % or if you want to combine specific plots differently.
end


% function plot_weight_evolution(results)
%     % Plots the evolution of average synaptic weights
%     NC = results.params_net.NC; NO = results.params_net.NO;
%     NE = results.params_net.NE; NI = results.params_net.NI;
%     L_sim = length(results.avg_pAA) - 1;
%     time_sim = linspace(0, results.params_sim.sim_time, L_sim);
% 
%     % Normalize weights
%     pAA_sim = results.avg_pAA(1:end-1) / (NC*NC);
%     pOO_sim = results.avg_pOO(1:end-1) / (NO*NO);
%     pOA_sim = results.avg_pOA(1:end-1) / (NC*NO);
%     pAO_sim = results.avg_pAO(1:end-1) / (NC*NO);
%     pAB_sim = results.avg_pAB(1:end-1) / (NC*NC); % Check NC*NC normalization
%     pEI_sim = results.avg_wEI(1:end-1) / (NE*NI);
%     pAI_sim = results.avg_wAI(1:end-1) / (NC*NI);
%     pOI_sim = results.avg_wOI(1:end-1) / (NO*NI);
% 
%     figure;
%     subplot(3,3,1); plot(time_sim, pAA_sim); ylabel('pAA'); title('Simulation Weights'); %
%     % ... plot other weights similarly ...
%     subplot(3,3,2); plot(time_sim, pOO_sim); ylabel('pOO'); %
%     subplot(3,3,3); plot(time_sim, pOA_sim); ylabel('pOA'); %
%     subplot(3,3,4); plot(time_sim, pAO_sim); ylabel('pAO'); %
%     subplot(3,3,5); plot(time_sim, pAB_sim); ylabel('pAB'); %
%     subplot(3,3,6); plot(time_sim, pEI_sim); ylabel('pEI'); %
%     subplot(3,3,7); plot(time_sim, pAI_sim); ylabel('pAI'); %
%     subplot(3,3,8); plot(time_sim, pOI_sim); ylabel('pOI'); xlabel('Time (ms)'); %
% end