function Conn = generate_connection_matrix(params_net)
    % Generates the connection matrix for a network with populations A, B, O, U, and I.

    % --- 1. Unpack Parameters ---
    rng(params_net.seed); % Set seed for reproducibility

    NA = params_net.NA; % Neurons only in assembly A
    NO = params_net.NO; % Neurons in overlap O
    NB = params_net.NB; % Neurons only in assembly B
    NU = params_net.NU; % Neurons not in any assembly (Unassigned)
    NI = params_net.NI;         % Inhibitory neurons

    NE = NA + NO + NB + NU; % Total excitatory neurons
    N_total = NE + NI;                      % Total neurons in the network

    p_conn = params_net.p_conn; % Global connection probability

    % Base strengths (can be overridden by specific J_XY values)
    J_base_EE = params_net.J_base_EE; % Base E-to-E strength
    J_base_EI = -params_net.g * params_net.J_base_EE; % Base E-to-I strength
    J_base_IE = params_net.J_base_IE; % Base I-to-E strength
    J_base_II = -params_net.g_II * params_net.J_base_IE; % Base I-to-I strength (using g_II if available, else g)


    % --- 2. Define Neuron Indices ---
    % Excitatory populations
    idx_A = 1:NA;
    idx_O = (NA + 1):(NA + NO);
    idx_B = (NA + NO + 1):(NA + NO + NB);
    idx_U = (NA + NO + NB + 1):NE;

    % All excitatory and inhibitory
    idx_E_all = 1:NE;
    idx_I_all = (NE + 1):N_total;

    % --- 3. Initialize Base Connection Matrix (based on p_conn) ---
    % Start with a matrix of potential connections (1s where rand < p_conn, 0s otherwise)
    potential_Conn = rand(N_total, N_total) < p_conn;
    Conn = zeros(N_total, N_total);

    % Populate with base strengths
    % E-E connections
    Conn(idx_E_all, idx_E_all) = potential_Conn(idx_E_all, idx_E_all) * J_base_EE;
    % E-I connections
    Conn(idx_E_all, idx_I_all) = potential_Conn(idx_E_all, idx_I_all) * J_base_EI;
    % I-E connections
    Conn(idx_I_all, idx_E_all) = potential_Conn(idx_I_all, idx_E_all) * J_base_IE;
    % I-I connections
    Conn(idx_I_all, idx_I_all) = potential_Conn(idx_I_all, idx_I_all) * J_base_II;

    % --- 4. Apply Specific Strengths for Population Interactions ---
    % These J_XY parameters are defined in set_network_parameters.m

    if isfield(params_net, 'J_AA') % Within population A (A to A)
        Conn(idx_A, idx_A) = potential_Conn(idx_A, idx_A) * params_net.J_AA;
    end
    if isfield(params_net, 'J_OO') % Within population O (O to O)
        Conn(idx_O, idx_O) = potential_Conn(idx_O, idx_O) * params_net.J_OO;
    end
    if isfield(params_net, 'J_BB') % Within population B (B to B)
        Conn(idx_B, idx_B) = potential_Conn(idx_B, idx_B) * params_net.J_BB;
    end
    if isfield(params_net, 'J_UU') % Within population U (U to U)
        Conn(idx_U, idx_U) = potential_Conn(idx_U, idx_U) * params_net.J_UU;
    end

    % Between A and O
    if isfield(params_net, 'J_AO') % A to O
        Conn(idx_A, idx_O) = potential_Conn(idx_A, idx_O) * params_net.J_AO;
    end
    if isfield(params_net, 'J_OA') % O to A
        Conn(idx_O, idx_A) = potential_Conn(idx_O, idx_A) * params_net.J_OA;
    end

    % Between A and B
    if isfield(params_net, 'J_AB') % A to B
        Conn(idx_A, idx_B) = potential_Conn(idx_A, idx_B) * params_net.J_AB;
    end
    if isfield(params_net, 'J_BA') % B to A
        Conn(idx_B, idx_A) = potential_Conn(idx_B, idx_A) * params_net.J_BA;
    end

    % Between O and B
    if isfield(params_net, 'J_OB') % O to B
        Conn(idx_O, idx_B) = potential_Conn(idx_O, idx_B) * params_net.J_OB;
    end
    if isfield(params_net, 'J_BO') % B to O
        Conn(idx_B, idx_O) = potential_Conn(idx_B, idx_O) * params_net.J_BO;
    end

    % Connections involving U
    if isfield(params_net, 'J_AU') % A to U
        Conn(idx_A, idx_U) = potential_Conn(idx_A, idx_U) * params_net.J_AU;
    end
    if isfield(params_net, 'J_UA') % U to A
        Conn(idx_U, idx_A) = potential_Conn(idx_U, idx_A) * params_net.J_UA;
    end
    if isfield(params_net, 'J_OU') % O to U
        Conn(idx_O, idx_U) = potential_Conn(idx_O, idx_U) * params_net.J_OU;
    end
    if isfield(params_net, 'J_UO') % U to O
        Conn(idx_U, idx_O) = potential_Conn(idx_U, idx_O) * params_net.J_UO;
    end
    if isfield(params_net, 'J_BU') % B to U
        Conn(idx_B, idx_U) = potential_Conn(idx_B, idx_U) * params_net.J_BU;
    end
    if isfield(params_net, 'J_UB') % U to B
        Conn(idx_U, idx_B) = potential_Conn(idx_U, idx_B) * params_net.J_UB;
    end


    % Connections to/from Inhibitory neurons
    if isfield(params_net, 'J_AI') % A to I
        Conn(idx_A, idx_I_all) = potential_Conn(idx_A, idx_I_all) * params_net.J_AI;
    end
    if isfield(params_net, 'J_OI') % O to I
        Conn(idx_O, idx_I_all) = potential_Conn(idx_O, idx_I_all) * params_net.J_OI;
    end
    if isfield(params_net, 'J_BI') % B to I
        Conn(idx_B, idx_I_all) = potential_Conn(idx_B, idx_I_all) * params_net.J_BI;
    end
    if isfield(params_net, 'J_UI') % U to I
        Conn(idx_U, idx_I_all) = potential_Conn(idx_U, idx_I_all) * params_net.J_UI;
    end

    if isfield(params_net, 'J_IA') % I to A
        Conn(idx_I_all, idx_A) = potential_Conn(idx_I_all, idx_A) * params_net.J_IA;
    end
    if isfield(params_net, 'J_IO') % I to O
        Conn(idx_I_all, idx_O) = potential_Conn(idx_I_all, idx_O) * params_net.J_IO;
    end
    if isfield(params_net, 'J_IB') % I to B
        Conn(idx_I_all, idx_B) = potential_Conn(idx_I_all, idx_B) * params_net.J_IB;
    end
    if isfield(params_net, 'J_IU') % I to U
        Conn(idx_I_all, idx_U) = potential_Conn(idx_I_all, idx_U) * params_net.J_IU;
    end
    
    if isfield(params_net, 'J_II') % I to I
        Conn(idx_I_all, idx_I_all) = potential_Conn(idx_I_all, idx_I_all) * params_net.J_II;
    end


    % --- 5. Remove Self-connections ---
    for i = 1:N_total
        Conn(i,i) = 0;
    end

    fprintf('New connection matrix generated with A, O, B, U, I populations.\n');
end