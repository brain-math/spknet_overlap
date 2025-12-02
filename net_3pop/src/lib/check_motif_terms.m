function check_motif_terms(ode_results)
% CHECK_MOTIF_TERMS_POLISHED Analyzes and visualizes motif term contributions.
%
%   This function takes the results from an ODE simulation and generates a
%   summary table and plots to compare the absolute and relative sizes of
%   different motif terms (m0, m1, m2_e, m2_i).
%
%   Args:
%       ode_results (struct): A structure containing the scalar values for
%                             pAB_m0, pAB_m1, pAB_m2_e, and pAB_m2_i.

% --- 1. Extract and Organize Data ---
% Group the motif values into a vector for easier processing.
motif_values = [ode_results.pAB_m0, ode_results.pAB_m1, ode_results.pAB_m2_e, ode_results.pAB_m2_i];

% Define labels for clear printing and plotting.
motif_labels = {'pAB_{m0}', 'pAB_{m1}', 'pAB_{m2e}', 'pAB_{m2i}'};

% --- 2. Calculate Relative Values ---
% Calculate the percentage of each term relative to the sum of all terms.
% This avoids issues with zero or negative values and shows contribution to a whole.
total_magnitude = sum(abs(motif_values));
relative_percent = (motif_values / total_magnitude) * 100;

% --- 3. Print Formatted Results to Command Window ---
% Display a clean, aligned table of the absolute and relative values.
fprintf('\n--- Motif Term Analysis ---\n');
fprintf('%-12s | %-18s | %s\n', 'Term', 'Absolute Value', 'Relative Contribution');
fprintf('-----------------------------------------------------------\n');
for i = 1:length(motif_values)
    fprintf('%-12s | %-18.4g | %.2f%%\n', motif_labels{i}, motif_values(i), relative_percent(i));
end
fprintf('-----------------------------------------------------------\n');
fprintf('%-12s | %-18.4g | %.2f%%\n', 'TOTAL', total_magnitude, sum(relative_percent));
fprintf('\n');


% --- 4. Create Improved Visualizations ---
% Use bar charts for a clearer comparison of discrete term magnitudes.
figure('Name', 'Motif Contribution Analysis');

% Subplot 1: Absolute Scale Visualization
subplot(2, 1, 1);
bar(motif_values);
title('Absolute Contribution of Motif Terms');
ylabel('Absolute Magnitude');
set(gca, 'XTickLabel', motif_labels); % Set labels for each bar
grid on;

% Subplot 2: Relative Scale Visualization
subplot(2, 1, 2);
bar(relative_percent);
title('Relative Contribution of Motif Terms');
ylabel('Contribution to Total (%)');
set(gca, 'XTickLabel', motif_labels); % Set labels for each bar
% ylim([-100, 100]); % Ensure y-axis is scaled to 100%
grid on;

end


% function check_motif_terms(ode_results)
% 
% % Print each terms corresponding to diff motifs
% pAB_m0 = ode_results.pAB_m0; pAB_m1 = ode_results.pAB_m1; pAB_m2_e = ode_results.pAB_m2_e; pAB_m2_i = ode_results.pAB_m2_i;
% motif_terms = [pAB_m0, pAB_m1, pAB_m2_e, pAB_m2_i];
% 
% min_motif_terms = min(motif_terms);
% figure
% bar(motif_terms / min_motif_terms);
% 
% end