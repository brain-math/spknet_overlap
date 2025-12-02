function stdp_integrals = calculate_stdp_integrals_from_mean(At, Ct0, Ft, params_neuron, params_stdp)
    % Calculates the various STDP integrals (S, SF, SB, SC, etc.)
    % Needs At, Ct0 (from modulation calc), synaptic filter Ft, params
    tau0 = params_neuron.tau0;
    fmax = 500/1000; nfreq = 500; dw = 2*fmax/nfreq; %
    tmax = 1/(2*dw); dt = 2*tmax/nfreq; % Check dt definition
    time = [-tmax:dt:tmax-dt]; %

    % Define STDP kernel L(s) in time domain
    L_func = define_stdp_kernel(time, params_stdp);
    
    % The 0-th motif as integral of the STDP function 
    stdp_integrals.S = params_stdp.int_S; % Or trapz(L_func*dt);

    % Calculate K(omega) = tau0 * <A(omega)> * F(omega)
    K_complex = tau0 * At(1,:) .* Ft; % Average over E-population
    C0_mean = Ct0(1,:); % Average C0 over E-population
    KI_complex = tau0 * At(2,:) .* Ft; % Average over I-population
    CI0_mean = Ct0(2,:); % Average C0 over E-population

    % Calculate time-domain functions via IFFT
    func_F_t = ifftshift(ifft(fftshift(K_complex .* C0_mean))) / dt; %
    func_B_t = ifftshift(ifft(fftshift(conj(K_complex) .* C0_mean))) / dt; %
    % Add calculations for SC_f, SC_b, S_sigma if needed
    func_fc_t = ifftshift(ifft(fftshift(K_complex .* K_complex .* C0_mean))) / dt; %
    func_cc_t = ifftshift(ifft(fftshift(K_complex .* C0_mean .* conj(K_complex)))) / dt; %
    func_bc_t = ifftshift(ifft(fftshift(C0_mean .* conj(K_complex) .* conj(K_complex) ))) / dt; %
    % Add calculations for SI_fc, SI_cc, SI_bc
    func_I_fc_t = ifftshift(ifft(fftshift(K_complex .* KI_complex .* C0_mean))) / dt; %
    func_I_cc_t = ifftshift(ifft(fftshift(K_complex .* CI0_mean .* conj(K_complex)))) / dt; %
    func_I_bc_t = ifftshift(ifft(fftshift(C0_mean .* conj(KI_complex) .* conj(K_complex) ))) / dt; %

    % Calculate integrals using trapezoidal rule
    stdp_integrals.S_F = trapz(time, L_func .* real(func_F_t)); %
    stdp_integrals.S_B = trapz(time, L_func .* real(func_B_t)); %
    % ... calculate SC_f, SC_b, S_sigma, SI, SC_I, SF_EI, SB_EI, SC_EIE, SC_EII etc. ...
    % This requires defining LI_func, K_complex_II, C0_mean_I etc.
    stdp_integrals.S_fc = trapz(time, L_func .* real(func_fc_t)); %
    stdp_integrals.S_cc = trapz(time, L_func .* real(func_cc_t)); %
    stdp_integrals.S_bc = trapz(time, L_func .* real(func_bc_t)); %
    % Also compute the coeffs for motifs involving inhibitory connections
    stdp_integrals.SI_fc = trapz(time, L_func .* real(func_I_fc_t)); %
    stdp_integrals.SI_cc = trapz(time, L_func .* real(func_I_cc_t)); %
    stdp_integrals.SI_bc = trapz(time, L_func .* real(func_I_bc_t)); %


    fprintf('STDP Integrals: S=%.4e, SF=%.4e, SB=%.4e, SC=%.4e\n', ...
            stdp_integrals.S, stdp_integrals.S_F, stdp_integrals.S_B, stdp_integrals.S_cc);
    fprintf('S_fc=%.4e, S_bc=%.4e\n', ...
            stdp_integrals.S_fc, stdp_integrals.S_bc);
    fprintf('SI_fc=%.4e, SI_cc=%.4e,, S_bc=%.4e\n', ...
            stdp_integrals.SI_fc, stdp_integrals.SI_cc, stdp_integrals.SI_bc);
end

function L_func = define_stdp_kernel(time, params_stdp)
    % define the L_func as the STDP function corresponding to the asym/sym
    % STDP curve

    L_func = zeros(size(time)); %initialize the STDP function the same size of time vector

    switch lower(params_stdp.rule_type)
        case 'sym'
            % Defines the time-domain STDP kernel L(s)
            Fdep_new = params_stdp.Fdep_new; Fpot_new = params_stdp.Fpot_new;
            tau_eSTDP = params_stdp.tau_eSTDP; tau_dep_shift = params_stdp.tau_dep_shift;
            L_func(time < 0) = Fdep_new .* exp(time(time<0)./tau_eSTDP) .* (tau_dep_shift + time(time<0)); %
            L_func(time >= 0) = Fpot_new .* exp(-time(time>=0)./tau_eSTDP) .* (tau_eSTDP - time(time>=0)); %
        % Add logic for old rule or mixed rule if needed
        case 'asym'
            Fdep_old = params_stdp.Fdep_old; Fpot_old = params_stdp.Fpot_old;
            tau_pot = params_stdp.tau_pot; tau_dep = params_stdp.tau_dep;
            L_func(time < 0) = Fdep_old .* exp(time(time<0) ./ tau_dep);
            L_func(time >= 0) = Fpot_old .* exp(-time(time>=0) ./ tau_pot);
        otherwise
            error('Invalid rule_type. Use ''sym'' for symmetric or ''asym'' for asymmetric.');
    end 
end