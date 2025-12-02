function params_net = set_network_parameters(overlap_case)
    % Defines network structure parameters, including population sizes
    % and specific connection strengths for the A, O, B, U, I network.

    % MODIFICATION: Handle function input
    % If no argument is provided, default to the 'large' overlap case.
    if nargin < 1
        overlap_case = 'large';
    end

    % --- Basic Network Properties ---
    params_net.seed = 10;         % Default seed for reproducibility, can be overridden later
    params_net.p_conn = 0.1;      % Global base connection probability

    % --- Population Sizes ---
    % Excitatory populations (using specified names NA, NO, NB, NU)
    % MODIFICATION: Use a switch statement to set population sizes
    % Using lower() makes the input case-insensitive (e.g., 'Large' also works)
    switch lower(overlap_case)
        case 'large'
            % Large overlap (NO), smaller specific populations (NA, NB)
            params_net.NA = 300;  % Neurons only in assembly A
            params_net.NO = 800;  % Neurons in overlap O
            params_net.NB = 100;  % Neurons only in assembly B
            fprintf('Network parameters set for LARGE overlap case (NO=%d).\n', params_net.NO);
            
        case 'small'
            % Small overlap (NO), larger specific populations (NA, NB)
            params_net.NA = 650;  % Neurons only in assembly A
            params_net.NO = 100;  % Neurons in overlap O
            params_net.NB = 450;  % Neurons only in assembly B
            fprintf('Network parameters set for SMALL overlap case (NO=%d).\n', params_net.NO);

        otherwise
            error("Invalid input '%s'. Please specify 'small' or 'large' for the overlap case.", overlap_case);
    end
    params_net.NU = 400;  % Neurons not in any assembly (Unassigned)

    % Calculate total excitatory neurons
    params_net.NE = params_net.NA + params_net.NO + params_net.NB + params_net.NU;

    % Inhibitory Population size (example: 20% of total excitatory)
    params_net.NI = 400;
    
    % Total neurons in the network
    params_net.N = params_net.NE + params_net.NI;

    % --- Base Synaptic Strengths & Ratios ---
    % Define a fundamental synaptic strength J
    params_net.j = 8;
    params_net.J = params_net.j / (params_net.N * params_net.p_conn); % This is the 'J' for intra-assembly connections

    params_net.g = 4.0;          % E-to-I strength factor ( J_EI = -g * J_some_E_strength )
    params_net.g_II = 4.0;       % I-to-I strength factor ( J_II = -g_II * J_some_I_strength )

    % Base strengths that generate_connection_matrix can use before specific overrides
    % These are useful if not all J_XY are specified below, or for connections
    % not covered by the specific AOBUI logic (though most will be).
    params_net.J_base_EE = params_net.J; % Default for unspecified E-E
    params_net.J_base_IE = params_net.J;       % Base I-to-E strength

    % --- Specific Excitatory Connection Strengths (J_XY from E-pop to E-pop) ---
    % The rule:
    % - Intra-assembly (A-A, O-O, B-B) and A-O, O-A, O-B, B-O connections are J_strength.
    % - Connections between A and B are J_strength * 0.1.
    % - Connections involving U or connections between distinct assemblies (not via O) are J_strength * 0.1.
    
    J = params_net.J;
    J_weak = J * 0.1;

    % Within A, O, B (these are "within their respective assemblies" conceptually)
    params_net.J_AA = J;
    params_net.J_OO = J; % Overlap is part of both assemblies, strong internal connections
    params_net.J_BB = J;
    
    % Connections defining Assembly A (A with O)
    params_net.J_AO = J; % A to O
    params_net.J_OA = J; % O to A

    % Connections defining Assembly B (B with O)
    params_net.J_OB = J; % O to B
    params_net.J_BO = J; % B to O

    % Connections between distinct assemblies A and B (not through O) are weak
    params_net.J_AB = J_weak; % A to B
    params_net.J_BA = J_weak; % B to A

    % Connections with Unassigned population U are weak
    params_net.J_UU = J_weak; % U to U (can be J or J_weak based on desired U properties)
    params_net.J_AU = J_weak;
    params_net.J_UA = J_weak;
    params_net.J_OU = J_weak;
    params_net.J_UO = J_weak;
    params_net.J_BU = J_weak;
    params_net.J_UB = J_weak;

    % --- Connections involving Inhibitory Neurons (I) ---
    % E to I: Generally -g * J. Assume J_strength for E populations.
    % You can make these specific per E-population if needed.
    params_net.J_AI = -params_net.g * J;
    params_net.J_OI = -params_net.g * J;
    params_net.J_BI = -params_net.g * J;
    params_net.J_UI = -params_net.g * J; % U to I might be weaker

    % I to E: Generally J_base_IE. Can be specific.
    params_net.J_IA = params_net.J_base_IE;
    params_net.J_IO = params_net.J_base_IE;
    params_net.J_IB = params_net.J_base_IE;
    params_net.J_IU = params_net.J_base_IE; % I to U

    % I to I
    params_net.J_II = -params_net.g_II * params_net.J_base_IE;

    fprintf('Network parameters set for AOBUI structure.\n');
end


