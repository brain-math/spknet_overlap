function params_stdp = set_stdp_parameters(J, rule_type)
    % Defines STDP rule parameters
    % Inputs:
    %   J - base parameter for weight scaling
    %   rule_type - 'sym' for symmetric or 'asym' for asymmetric
    
    % Default to symmetric if no rule_type provided
    if nargin < 2
        rule_type = 'sym';
    end
    
    switch lower(rule_type)
        case 'sym'
            params_stdp.wmaxEE = J * 3; % Or J*20 as used later
            params_stdp.int_S = -params_stdp.wmaxEE / 9000 / 4.5; %
            % ... New rule params (Fdep_new, Fpot_new, tau_eSTDP, shifts)
            params_stdp.Fdep_new = params_stdp.wmaxEE / (3000*3);
            params_stdp.Fpot_new = params_stdp.wmaxEE / (3000*3);
            params_stdp.tau_eSTDP = 30;
            tau_eSTDP_shift = params_stdp.int_S / (params_stdp.Fdep_new * params_stdp.tau_eSTDP);
            params_stdp.tau_dep_shift = params_stdp.tau_eSTDP + tau_eSTDP_shift; %
            params_stdp.rule_type = 'sym';
        case 'asym'
            params_stdp.tau_pot = 30; % symmetric parameters
            params_stdp.tau_dep = 30; 
            params_stdp.wmaxEE = J * 3; % Or J*20 as used later
            params_stdp.int_S = - params_stdp.wmaxEE / 9000 / 3;
            % compute corresponding Fdep and Fpot
            Fdep_old = -params_stdp.wmaxEE / 300;
            Fpot_old = (-Fdep_old * params_stdp.tau_dep + params_stdp.int_S) / params_stdp.tau_pot;
            % pass parameters
            params_stdp.Fdep_old = Fdep_old;
            params_stdp.Fpot_old = Fpot_old;
            params_stdp.rule_type = 'asym';
         otherwise
            error('Invalid rule_type. Use ''sym'' for symmetric or ''asym'' for asymmetric.');
    end   
    % ... iSTDP params (tau_I, FI, rE_bar, wmaxEI)
    params_stdp.tau_I = 30;
    params_stdp.FI = -params_stdp.wmaxEE / 100;
    params_stdp.rE_bar = 12 / 1000;
    params_stdp.wmaxEI = params_stdp.wmaxEE * (-4); % Example, check original calculation
end