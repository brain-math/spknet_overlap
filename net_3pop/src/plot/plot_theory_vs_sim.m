function plot_theory_vs_sim(sim_results, ode_results, params_net, params_sim)
% 6. Compare ODE results with Simulation Weight Evolution
% Full plot code
figure;

% Define simulation time vector
% Assuming sim_results.avg_pAA is representative for the length of simulation data arrays
% or that all relevant sim_results.avg_XXX arrays have a compatible length.
if isfield(sim_results, 'avg_pAA') && ~isempty(sim_results.avg_pAA)
    L_sim = length(sim_results.avg_pAA) - 1;
else
    % Fallback or error if avg_pAA is not available to define L_sim
    % For example, using another field if it's guaranteed to exist:
    if isfield(sim_results, 'avg_wOI') && ~isempty(sim_results.avg_wOI)
        L_sim = length(sim_results.avg_wOI) - 1;
    else
        error('Cannot determine the length for simulation data (L_sim). Neither sim_results.avg_pAA nor sim_results.avg_wOI are available or are empty.');
    end
end
time_sim_full = linspace(0, params_sim.sim_time, L_sim);
% Set neuron numbers;
NA = params_net.NA;
NO = params_net.NO;
NB = params_net.NB;
NU = params_net.NU;
NE = params_net.NE;
NI = params_net.NI;

% General plot settings
fontSize = 12; % Font size for labels and subplot titles


% --- Subplot row 1: A as post syn population ---
subplot(4,4,1);
plot(ode_results.time, ode_results.pAA);
hold on;
pAA_sim = sim_results.avg_wAA(1:end-1) / (NA*NA); % Assuming NC is defined
plot(time_sim_full(1:length(pAA_sim)), pAA_sim);
hold off;
legend('Theory ODE', 'Simulation');
ylabel('pAA', 'Fontsize', fontSize);
title('pAA: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,2);
plot(ode_results.time, ode_results.pAO);
hold on;
pAO_sim = sim_results.avg_wAO(1:end-1) / (NA*NO); % Assuming NC is defined
plot(time_sim_full(1:length(pAO_sim)), pAO_sim);
hold off;
ylabel('pAO', 'Fontsize', fontSize);
title('pAO: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,3);
plot(ode_results.time, ode_results.pAB);
hold on;
pAB_sim = sim_results.avg_wAB(1:end-1) / (NA*NB); % Assuming NC is defined
plot(time_sim_full(1:length(pAB_sim)), pAB_sim);
hold off;
ylabel('pAB', 'Fontsize', fontSize);
title('pAB: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,4);
plot(ode_results.time, ode_results.pAU);
hold on;
pAU_sim = sim_results.avg_wAU(1:end-1) / (NA*NU); % Assuming NC is defined
plot(time_sim_full(1:length(pAU_sim)), pAU_sim);
hold off;
ylabel('pAU', 'Fontsize', fontSize);
title('pAU: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% -----------------------------------------------
% --- Subplot row 2: O as post syn population ---
subplot(4,4,5);
plot(ode_results.time, ode_results.pOA);
hold on;
pOA_sim = sim_results.avg_wOA(1:end-1) / (NO*NA); % Assuming NC is defined
plot(time_sim_full(1:length(pOA_sim)), pOA_sim);
hold off;
ylabel('pOA', 'Fontsize', fontSize);
title('pOA: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,6);
plot(ode_results.time, ode_results.pOO);
hold on;
pOO_sim = sim_results.avg_wOO(1:end-1) / (NO*NO); % Assuming NC is defined
plot(time_sim_full(1:length(pOO_sim)), pOO_sim);
hold off;
ylabel('pOO', 'Fontsize', fontSize);
title('pOO: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,7);
plot(ode_results.time, ode_results.pOB);
hold on;
pOB_sim = sim_results.avg_wOB(1:end-1) / (NO*NB); % Assuming NC is defined
plot(time_sim_full(1:length(pOB_sim)), pOB_sim);
hold off;
ylabel('pOB', 'Fontsize', fontSize);
title('pOB: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,8);
plot(ode_results.time, ode_results.pOU);
hold on;
pOU_sim = sim_results.avg_wOU(1:end-1) / (NO*NU); % Assuming NC is defined
plot(time_sim_full(1:length(pOU_sim)), pOU_sim);
hold off;
ylabel('pOU', 'Fontsize', fontSize);
title('pOU: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% -----------------------------------------------
% --- Subplot row 3: B as post syn population ---
subplot(4,4,9);
plot(ode_results.time, ode_results.pBA);
hold on;
pBA_sim = sim_results.avg_wBA(1:end-1) / (NB*NA); % Assuming NC is defined
plot(time_sim_full(1:length(pBA_sim)), pBA_sim);
hold off;
ylabel('pBA', 'Fontsize', fontSize);
title('pBA: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,10);
plot(ode_results.time, ode_results.pBO);
hold on;
pBO_sim = sim_results.avg_wBO(1:end-1) / (NB*NO); % Assuming NC is defined
plot(time_sim_full(1:length(pBO_sim)), pBO_sim);
hold off;
ylabel('pBO', 'Fontsize', fontSize);
title('pBO: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,11);
plot(ode_results.time, ode_results.pBB);
hold on;
pBB_sim = sim_results.avg_wBB(1:end-1) / (NB*NB); % Assuming NC is defined
plot(time_sim_full(1:length(pBB_sim)), pBB_sim);
hold off;
ylabel('pBB', 'Fontsize', fontSize);
title('pBB: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,12);
plot(ode_results.time, ode_results.pBU);
hold on;
pBU_sim = sim_results.avg_wBU(1:end-1) / (NB*NU); % Assuming NC is defined
plot(time_sim_full(1:length(pBU_sim)), pBU_sim);
hold off;
ylabel('pBU', 'Fontsize', fontSize);
title('pBU: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% -----------------------------------------------
% --- Subplot row 4: U as post syn population ---
subplot(4,4,13);
plot(ode_results.time, ode_results.pUA);
hold on;
pUA_sim = sim_results.avg_wUA(1:end-1) / (NU*NA); % Assuming NC is defined
plot(time_sim_full(1:length(pUA_sim)), pUA_sim);
hold off;
ylabel('pUA', 'Fontsize', fontSize);
title('pUA: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,14);
plot(ode_results.time, ode_results.pUO);
hold on;
pUO_sim = sim_results.avg_wUO(1:end-1) / (NU*NO); % Assuming NC is defined
plot(time_sim_full(1:length(pUO_sim)), pUO_sim);
hold off;
ylabel('pUO', 'Fontsize', fontSize);
title('pUO: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,15);
plot(ode_results.time, ode_results.pUB);
hold on;
pUB_sim = sim_results.avg_wUB(1:end-1) / (NU*NB); % Assuming NC is defined
plot(time_sim_full(1:length(pUB_sim)), pUB_sim);
hold off;
ylabel('pUB', 'Fontsize', fontSize);
title('pUB: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

subplot(4,4,16);
plot(ode_results.time, ode_results.pUU);
hold on;
pUU_sim = sim_results.avg_wUU(1:end-1) / (NU*NU); % Assuming NC is defined
plot(time_sim_full(1:length(pUU_sim)), pUU_sim);
hold off;
ylabel('pUU', 'Fontsize', fontSize);
title('pUU: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

%%
% ----------------------
% Figure of inhibitory weights
figure(2)
% --- Subplot 1: pAI ---
subplot(1,4,1);
plot(ode_results.time, ode_results.pAI); % Assuming ode_results.pAI exists
hold on;
% Assuming sim_results.avg_wAI, NC, NI exist (NA maps to NC)
pAI_sim = sim_results.avg_wAI(1:end-1) / (NA*NI); % Assuming NI is defined
plot(time_sim_full(1:length(pAI_sim)), pAI_sim);
hold off;
ylabel('wAI', 'Fontsize', fontSize);
title('wAI: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% --- Subplot 2: pOI ---
subplot(1,4,2);
plot(ode_results.time, ode_results.pOI); % Assuming ode_results.pAI exists
hold on;
% Assuming sim_results.avg_wAI, NC, NI exist (NA maps to NC)
pOI_sim = sim_results.avg_wOI(1:end-1) / (NO*NI); % Assuming NI is defined
plot(time_sim_full(1:length(pOI_sim)), pOI_sim);
hold off;
ylabel('wOI', 'Fontsize', fontSize);
title('wOI: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% --- Subplot 3: pBI ---
subplot(1,4,3);
plot(ode_results.time, ode_results.pBI); % Assuming ode_results.pAI exists
hold on;
% Assuming sim_results.avg_wAI, NC, NI exist (NA maps to NC)
pBI_sim = sim_results.avg_wBI(1:end-1) / (NB*NI); % Assuming NI is defined
plot(time_sim_full(1:length(pBI_sim)), pBI_sim);
hold off;
ylabel('wBI', 'Fontsize', fontSize);
title('wBI: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% --- Subplot 4: pUI ---
subplot(1,4,4);
plot(ode_results.time, ode_results.pUI); % Assuming ode_results.pAI exists
hold on;
% Assuming sim_results.avg_wAI, NC, NI exist (NA maps to NC)
pUI_sim = sim_results.avg_wUI(1:end-1) / (NU*NI); % Assuming NI is defined
plot(time_sim_full(1:length(pUI_sim)), pUI_sim);
hold off;
ylabel('wUI', 'Fontsize', fontSize);
title('wUI: Theory vs Simulation', 'Fontsize', fontSize);
xlabel('Time (ms)', 'Fontsize', fontSize);

% --- Subplot 9: (Optional - can be left empty or used for another plot) ---
% subplot(3,3,9);
% ...

% Add an overall title to the figure
sgtitle('Comparison of ODE Results with Simulation Weight Evolution', 'Fontsize', fontSize + 4, 'FontWeight', 'bold');

end