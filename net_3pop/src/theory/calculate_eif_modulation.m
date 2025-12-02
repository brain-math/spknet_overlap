function [At, Asigma, Ct0, freq, time] = calculate_eif_modulation(Rth_vec, Conn, params_neuron)
% Calculates the EIF neuron modulation functions (susceptibility At, Asigma)
% and the baseline auto-correlation spectrum Ct0 using theoretical steady-state rates.
%
% Args:
%   Rth_vec (Nx1 vector): Theoretical steady-state firing rates (in Hz) for each neuron.
%   Conn (NxN matrix): The connection matrix used for rate calculation.
%   params_neuron (struct): Structure containing neuron parameters
%                            (tau0, E0, DeltaT, VT, Vth, Vre, ref, sigma, c, dV, Vlb, mu_in, tau_syn).
%                            May need sigma1, sigma2 if structured noise affects modulation.
%   params_sim (struct): Structure containing simulation parameters (for frequency setup).
%
% Returns:
%   At (Nxnfreq matrix): Susceptibility to mean input perturbation (sp/s / input_unit).
%   Asigma (Nxnfreq matrix): Susceptibility to noise variance perturbation.
%   Ct0 (Nxnfreq matrix): Baseline auto-correlation spectrum (sp^2/s).
%   freq (1xnfreq vector): Frequency vector (in kHz, matching original).
%   time (1xnfreq vector): Time vector corresponding to freq via IFFT (in ms).

fprintf('Calculating EIF modulations (At, Asigma, Ct0)...\n');
tic;

% --- Parameters ---
N = size(Conn, 1);
tau0 = params_neuron.tau0;
mu_in = params_neuron.mu_in;
tau_syn = params_neuron.tau_syn;
sigma = params_neuron.sigma; % Base noise sigma

% Add structured noise components if they influence the *average* sigma used for modulation
% Check if sigma1/sigma2 from the original script should be included here.
% Assuming they only affected the steady-state rate calculation for now.
sigma_vec = sigma^2 * ones(N, 1);
% If sigma1, sigma2 modify the *background* noise level for modulation calc:
% if isfield(params_neuron, 'sigma1') && isfield(params_neuron, 'sigma2')
%     NC = params_net.NC; % Needs params_net if using cluster structure here
%     NO = params_net.NO;
%     NE = params_net.NE;
%     sigma_vec(1:NC+NO) = sigma_vec(1:NC+NO) + params_neuron.sigma1^2;
%     sigma_vec(NC+1:NE) = sigma_vec(NC+1:NE) + params_neuron.sigma2^2; % Check indices
% end


% --- Frequency and Time Setup (matching original script) ---
fmax = 500 / 1000; % 500 Hz expressed in kHz for consistency with original freq units
nfreq = 500;       % Sample number
dw = 2 * fmax / nfreq; % Frequency step (kHz)

% Ensure frequencies cover negative, positive, excluding zero if needed by Nov20 function
freq_neg = -fmax : dw : -dw;
freq_pos = dw : dw : fmax; % Original script seems to miss the last point fmax? Check Nov20 input req.
% freq = [-fmax : dw : fmax-dw]; % Original version
freq = [freq_neg, freq_pos]; % Symmetric non-zero frequencies

% Time domain setup for IFFT later
tmax_ifft = 1 / (2 * dw); % Max time in ms (since dw is in kHz)
dt_ifft = 2 * tmax_ifft / length(freq); % Time step in ms
time = -tmax_ifft : dt_ifft : tmax_ifft - dt_ifft; % Time vector in ms

% --- Calculate effective inputs for each neuron based on Rth_vec ---
input_th = tau0 * Conn * (Rth_vec) + mu_in; % Mean input (Rth_vec assumed in Hz)
% Effective sigma based on mean field (adjust if different noise model needed)
sigma2_th = (tau0 * Conn.^2 * (Rth_vec)) / (4 * tau_syn) + sigma_vec;
sigma_th = sqrt(sigma2_th);

% --- Prepare parameters structure for Nov20_2019_EIF_mod_fpt_th ---
% Extract necessary params from params_neuron
E0 = params_neuron.E0; DeltaT = params_neuron.DeltaT; VT = params_neuron.VT;
Vth = params_neuron.Vth; Vre = params_neuron.Vre; ref = params_neuron.ref;
c = params_neuron.c; dV = params_neuron.dV; Vlb = params_neuron.Vlb;

% Base parameter vector (sigma_eff will be updated in loop)
params_th_base = [E0, DeltaT, VT, tau0, Vth, Vre, ref, NaN, c, dV, Vlb]; % NaN placeholder for sigma

% --- Initialize Output Matrices ---
At = zeros(N, length(freq));
Asigma = zeros(N, length(freq));
Ct0 = zeros(N, length(freq));

% --- Loop through each neuron and calculate modulation ---
% Check if Nov20_2019_EIF_mod_fpt_th is vectorized; if not, loop is needed.
h = waitbar(0, 'Calculating modulation for each neuron...');
for i = 1:N
    mu_in_eff = input_th(i); % Effective mean input for neuron i
    sigma_eff = sigma_th(i); % Effective noise std dev for neuron i

    % Update the sigma parameter in the temporary structure
    params_th_loop = params_th_base;
    params_th_loop(8) = sigma_eff; % Insert neuron's specific sigma

    % Call the core modulation function (ensure it's on the path)
    % Assuming the function takes freq (kHz), mu_eff, params_th_loop
    % Assuming output units are: rates (Hz), p0 (?), At (Hz/mV?), Asigma(?), fr(?), fi(?), Ct0 (Hz?)
    % Check and potentially scale outputs if needed (e.g., At from Hz/mV to sp/s / unit)
    try
        [~, ~, At_i, Asigma_i, ~, ~, Ct0_i] = Nov20_2019_EIF_mod_fpt_th(freq, mu_in_eff, params_th_loop);

        At(i, :) = At_i; % Store results for neuron i
        Asigma(i, :) = Asigma_i;
        Ct0(i, :) = Ct0_i;
    catch ME
        warning('Error calling Nov20_2019_EIF_mod_fpt_th for neuron %d: %s', i, ME.message);
        % Handle error, maybe skip neuron or stop
        close(h); % Close waitbar on error
        rethrow(ME);
    end

    if mod(i, 50) == 0 % Update waitbar periodically
        waitbar(i/N, h, sprintf('Calculating modulation for neuron %d/%d...', i, N));
    end
end
close(h); % Close the waitbar

% --- Unit Conversion (Optional but Recommended) ---
% The original script comments suggest At and Ct0 might need scaling by 1000.
% This depends ENTIRELY on the output units of Nov20_2019_EIF_mod_fpt_th.
% If At is in (kHz/mV) and Ct0 is in (kHz), scale to (sp/s / mV) and (sp^2/s)
% At = At * 1000;
% Ct0 = Ct0 * 1000;
% Asigma might also need scaling depending on its units. Check the source function.
fprintf('Finished calculating modulations. Elapsed time: %.2f seconds.\n', toc);

end