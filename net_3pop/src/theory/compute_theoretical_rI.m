function [rI_star, diagnostics] = compute_theoretical_rI(Conn, params_net, params_neuron, rE_bar)
    % COMPUTE_THEORETICAL_RI Computes the theoretical mean inhibitory firing rate rI.
    %
    % This function assumes:
    % 1. All Excitatory neurons fire at a fixed rate rE_bar (guaranteed by homeostatic STDP).
    % 2. The Inhibitory population firing rate rI is the solution to the self-consistent
    %    mean-field equation: rI = f(mu_I(rI), sigma_I(rI)).
    %
    % Inputs:
    %   Conn          : The connectivity matrix (N x N).
    %   params_net    : Network parameter structure (must contain NE, N).
    %   params_neuron : Neuron parameter structure (tau0, tau_syn, etc.).
    %   rE_bar        : Target Excitatory firing rate in kHz (e.g., 12/1000).
    %
    % Outputs:
    %   rI_star       : The calculated inhibitory rate (kHz).
    %   diagnostics   : Struct containing effective weights and variances.

    % 1. Extract Network Indices
    NE = params_net.NE;
    N = params_net.N;
    
    % Validate dimensions
    if size(Conn, 1) ~= N
        error('Conn matrix size (%d) does not match params_net.N (%d)', size(Conn,1), N);
    end
    
    idx_E = 1:NE;
    idx_I = NE+1:N;
    
    % 2. Compute Effective Mean-Field Couplings
    % We average the total input weight received by single Inhibitory neurons.
    % w_EI_eff: Average total weight from E population to an I neuron
    % w_II_eff: Average total weight from I population to an I neuron
    
    % Sum over columns (sources), then mean over rows (targets)
    wEI_eff = mean(sum(Conn(idx_I, idx_E), 2));
    wII_eff = mean(sum(Conn(idx_I, idx_I), 2));
    
    % 3. Compute Effective Noise Couplings (Variance terms)
    % Following the logic in calculate_mean_field_rates: sigma^2 ~ Conn.^2
    Conn_sq = Conn.^2;
    w2EI_eff = mean(sum(Conn_sq(idx_I, idx_E), 2));
    w2II_eff = mean(sum(Conn_sq(idx_I, idx_I), 2));
    
    % 4. Define the Self-Consistent Equation
    % rI = f(mu(rI), sigma(rI))
    % We solve for root of: g(rI) = rI - f(mu(rI), sigma(rI)) = 0
    
    % Constants
    tau0 = params_neuron.tau0;
    tau_syn = params_neuron.tau_syn;
    mu_in = params_neuron.mu_in;
    sigma_base = params_neuron.sigma; % Base noise
    
    % Function handle for the error
    calc_rate_diff = @(rI_guess) solve_step(rI_guess, rE_bar, wEI_eff, wII_eff, ...
                                            w2EI_eff, w2II_eff, mu_in, sigma_base, ...
                                            tau0, tau_syn, params_neuron);
                                        
    % 5. Solve using Bisection Method
    % Range: 0 Hz to 1000 Hz (0 to 1.0 in kHz)
    r_low = 0;
    r_high = 1.0; 
    tol = 1e-6; % Tolerance
    max_iter = 100;
    
    % Check bounds
    f_low = calc_rate_diff(r_low);
    f_high = calc_rate_diff(r_high);
    
    if f_low * f_high > 0
        warning('Root might not be bracketed in [0, 1000] Hz. f(0)=%f, f(1)=%f', f_low, f_high);
        % Heuristic fallback: if f(0) > 0 and f(1) > 0, rI is likely very high or unstable
    end
    
    r_mid = r_low;
    for iter = 1:max_iter
        r_mid = (r_low + r_high) / 2;
        f_mid = calc_rate_diff(r_mid);
        
        if abs(f_mid) < tol
            break;
        end
        
        % If g(rI) is increasing (because LHS rI increases and RHS f(rI) decreases due to inhibition)
        % Then if f_mid < 0 implies r_mid < f(r_mid), so we need higher r.
        % However, let's strictly rely on signs.
        if f_low * f_mid < 0
            r_high = r_mid;
            f_high = f_mid;
        else
            r_low = r_mid;
            f_low = f_mid;
        end
    end
    
    rI_star = r_mid;
    
    % Pack diagnostics
    diagnostics.wEI_eff = wEI_eff;
    diagnostics.wII_eff = wII_eff;
    diagnostics.iterations = iter;
    diagnostics.final_diff = f_mid;

    fprintf('Calculated rI: %.4f Hz (Target rE: %.4f Hz)\n', rI_star*1000, rE_bar*1000);
end

function diff = solve_step(rI, rE, wEI, wII, w2EI, w2II, mu_in, sigma_base, tau0, tau_syn, params)
    % 1. Calculate Mean Input (mu)
    % mu_I = tau0 * (Input_from_E + Input_from_I) + mu_in
    input_mean = tau0 * (wEI * rE + wII * rI) + mu_in;
    
    % 2. Calculate Noise (sigma)
    % sigma^2 = (tau0 / 4*tau_syn) * (SumSq_E*rE + SumSq_I*rI) + sigma_base^2
    sigma2_th = (tau0 / (4 * tau_syn)) * (w2EI * rE + w2II * rI) + sigma_base^2;
    sigma_th = sqrt(sigma2_th);
    
    % 3. Calculate Rate using EIF transfer function
    % Assumption: calculate_eif_steady_state is available in path
    [f_out, ~] = calculate_eif_steady_state(input_mean, sigma_th, params);
    
    % 4. Return difference (Root finding: rI - f(rI) = 0)
    diff = rI - f_out;
end