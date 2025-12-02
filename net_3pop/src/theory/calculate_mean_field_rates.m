function Rth = calculate_mean_field_rates(Conn, params_neuron, N)
     % Iteratively calculates theoretical steady-state firing rates
     mu_in = params_neuron.mu_in;
     tau0 = params_neuron.tau0;
     sigma = params_neuron.sigma;
     sigma1 = params_neuron.sigma1; % Assumes sigma1/sigma2 are defined in params_neuron
     sigma2 = params_neuron.sigma2;
     tau_syn = params_neuron.tau_syn;

     r0_vec = ones(N, 1) * 10 / 1000; % Initial guess
     itr_num = 200; %
     itr_step = 0.3; %
     rates_th = zeros(N, itr_num + 1);
     rates_th(:, 1) = r0_vec;
     sigma_vec = sigma^2 * ones(N, 1); % Base noise
     % Add structured noise if applicable (check original sigma_vec logic)
     % sigma_vec(1:NC+NO) = sigma_vec(1:NC+NO) + sigma1^2;
     % sigma_vec(NC+1:NE) = sigma_vec(NC+1:NE) + sigma2^2; % Check indices

     fprintf('Calculating theoretical rates...\n');
     for k = 1:itr_num
         input_th = tau0 * Conn * rates_th(:, k) + mu_in; %
         % Simplified noise term, original uses Conn.^2 - revise if needed
         sigma2_th = (tau0 * Conn.^2 * rates_th(:, k)) / (4 * tau_syn) + sigma_vec; %
         sigma_th = sqrt(sigma2_th);

         F_rates = zeros(N, 1);
         for i = 1:N
              [F_rates(i), ~] = calculate_eif_steady_state(input_th(i), sigma_th(i), params_neuron); %
         end

         rates_th(:, k + 1) = rates_th(:, k) + itr_step * (-rates_th(:, k) + F_rates); %
         % Optional: add error calculation/check
     end
     Rth = rates_th(:, end); % Return last iteration rates in Hz
     fprintf('Theoretical rates calculated.\n');
end