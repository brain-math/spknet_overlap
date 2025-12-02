function ode_results = simulate_weight_dynamics_ode(initial_weights, rates, stdp_integrals, params_net, params_stdp, params_sim)
    % Simulates the ODE system for average weights pAA, pOO, etc.
    p0 = params_net.p_conn;
    NA = params_net.NA; NO = params_net.NO; NB = params_net.NB; NU = params_net.NU;
    NI = params_net.NI;
    NE = NA + NO + NB + NU;
    wmax_E = params_stdp.wmaxEE; % Use the correct wmax
    rA = rates.rA; rO = rates.rO; rB = rates.rB; rU = rates.rU; 
    rI = rates.rI; % Needs calculated rates (e.g., from theoretical mean field or simulation averages)
    rE_bar = params_stdp.rE_bar;

    S = stdp_integrals.S; SF = stdp_integrals.S_F; SB = stdp_integrals.S_B; S_cc = stdp_integrals.S_cc;
    S_fc = stdp_integrals.S_fc; S_bc = stdp_integrals.S_bc;
    SI_fc = stdp_integrals.SI_fc; 
    SI_cc = stdp_integrals.SI_cc;
    SI_bc = stdp_integrals.SI_bc;
    % Assume other required integrals (SC_I, S_cf, S_bc, SI, SF_EI, SB_EI etc.) are in stdp_integrals

    dt_th = 1; % ODE time step
    T_th = params_sim.sim_time; % Match simulation time?
    time_th = dt_th:dt_th:T_th;
    n_steps = length(time_th);

    % Initialize weight vectors
    pAA = zeros(1, n_steps); pOA = zeros(1, n_steps); % etc. % pre-syn population: A
    pBA = zeros(1, n_steps); pUA = zeros(1, n_steps);
    % pre-syn population: O
    pAO = zeros(1, n_steps); pOO = zeros(1, n_steps); 
    pBO = zeros(1, n_steps); pUO = zeros(1, n_steps);
    % pre-syn population: B
    pAB = zeros(1, n_steps); pOB = zeros(1, n_steps); 
    pBB = zeros(1, n_steps); pUB = zeros(1, n_steps);
    % pre-syn population: U
    pAU = zeros(1, n_steps); pOU = zeros(1, n_steps); 
    pBU = zeros(1, n_steps); pUU = zeros(1, n_steps);
    % pEI = zeros(1, n_steps);
    % Seperate pAI and pOI, it may not be possible since in the parameter now
    % they are almost the same
    pAI = zeros(1, n_steps); pOI = zeros(1, n_steps);
    pBI = zeros(1, n_steps); pUI = zeros(1, n_steps);

    % Initial conditions
    % pre-syn population: A
    pAA(1) = initial_weights.wAA; pOA(1) = initial_weights.wOA; % Use initial conditions
    pBA(1) = initial_weights.wBA; pUA(1) = initial_weights.wUA;
    % pre-syn population: O
    pAO(1) = initial_weights.wAO; pOO(1) = initial_weights.wOO; % Use initial conditions
    pBO(1) = initial_weights.wBO; pUO(1) = initial_weights.wUO;
    % pre-syn population: B
    pAB(1) = initial_weights.wAB; pOB(1) = initial_weights.wOB; % Use initial conditions
    pBB(1) = initial_weights.wBB; pUB(1) = initial_weights.wUB;
    % pre-syn population: U
    pAU(1) = initial_weights.wAU; pOU(1) = initial_weights.wOU; % Use initial conditions
    pBU(1) = initial_weights.wBU; pUU(1) = initial_weights.wUU;

    % Initialize the Inhibitory connection weights
    % pEI needs careful initialization based on pAI/pOI or bisection method
    pAI(1) = initial_weights.wAI; pOI(1) = initial_weights.wOI;
    pBI(1) = initial_weights.wBI; pUI(1) = initial_weights.wUI;
    % Initialize the non-plastic weights 
    pIE = initial_weights.wIE; % Need pIE, pII if used in ODEs
    pII = initial_weights.wII;

    % simplified weights
    W = pAA(1);
    w = pAB(1);

    fprintf('Simulating weight ODEs...\n');
    for i = 1:n_steps - 1
        % Euler integration for each weight ODE
        % ---------------------------------------------
        % pre-syn population: A
        dpAA = p0*S*rA*rA + pAA(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NA + NO) * W^2 ) + ...
               NI * p0 * (SI_fc * pAI(i) * pIE(1) + SI_cc * pAI(i) * pAI(i) + SI_bc * pIE(1) * pAI(i) ) ; % Complete ODE from file
        pAA(i+1) = min(pAA(i) + dt_th * dpAA, wmax_E); % Apply ceiling

        dpOA = p0*S*rO*rA + pOA(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NA + NO) * W^2 ) + ... 
               NI * p0 * (SI_fc * pOI(i) * pIE(1) + SI_cc * pOI(i) * pAI(i) + SI_bc * pIE(1) * pOI(i) ) ; % Complete ODE from file
        pOA(i+1) = min(pOA(i) + dt_th * dpOA, wmax_E); % Apply ceiling

        dpBA = p0*S*rB*rA + pBA(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NO * W^2 ) + ...  
               NI * p0 * (SI_fc * pBI(i) * pIE(1) + SI_cc * pBI(i) * pAI(i) + SI_bc * pIE(1) * pAI(i) ) ; % Complete ODE from file
        pBA(i+1) = min(pBA(i) + dt_th * dpBA, wmax_E); % Apply ceiling

        dpUA = p0*S*rU*rA + pUA(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * w^2 ) + ...  
               NI * p0 * (SI_fc * pUI(i) * pIE(1) + SI_cc * pUI(i) * pAI(i) + SI_bc * pIE(1) * pAI(i) ) ; % Complete ODE from file
        pUA(i+1) = min(pUA(i) + dt_th * dpUA, wmax_E); % Apply ceiling

        % ---------------------------------------------
        % pre-syn population: O   
        dpAO = p0*S*rA*rO + pAO(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NA + NO) * W^2 ) + ...  
               NI * p0 * (SI_fc * pAI(i) * pIE(1) + SI_cc * pAI(i) * pOI(i) + SI_bc * pIE(1) * pOI(i) ) ; % Complete ODE from file
        pAO(i+1) = min(pAO(i) + dt_th * dpAO, wmax_E); % Apply ceiling

        dpOO = p0*S*rO*rO + pOO(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NA + NO + NB) * W^2 ) + ...  
               NI * p0 * (SI_fc * pOI(i) * pIE(1) + SI_cc * pOI(i) * pOI(i) + SI_bc * pIE(1) * pOI(i) ) ; % Complete ODE from file
        pOO(i+1) = min(pOO(i) + dt_th * dpOO, wmax_E); % Apply ceiling

        dpBO = p0*S*rB*rO + pBO(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NO + NB) * W^2 ) + ...  
               NI * p0 * (SI_fc * pBI(i) * pIE(1) + SI_cc * pBI(i) * pOI(i) + SI_bc * pIE(1) * pOI(i) ) ; % Complete ODE from file
        pBO(i+1) = min(pBO(i) + dt_th * dpBO, wmax_E); % Apply ceiling

        dpUO = p0*S*rU*rO + pUO(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * w^2 ) + ...  
               NI * p0 * (SI_fc * pUI(i) * pIE(1) + SI_cc * pUI(i) * pOI(i) + SI_bc * pIE(1) * pOI(i) ) ; % Complete ODE from file
        pUO(i+1) = min(pUO(i) + dt_th * dpUO, wmax_E); % Apply ceiling

        % ---------------------------------------------
        % pre-syn population: B 
        dpAB = p0*S*rA*rB + pAB(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NO * W^2 ) + ...  
               NI * p0 * (SI_fc * pAI(i) * pIE(1) + SI_cc * pAI(i) * pBI(i) + SI_bc * pIE(1) * pBI(i) ) ; % Complete ODE from file
        pAB(i+1) = min(pAB(i) + dt_th * dpAB, wmax_E); % Apply ceiling

        dpOB = p0*S*rO*rB + pOB(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NO + NB) * W^2 ) + ...  
               NI * p0 * (SI_fc * pOI(i) * pIE(1) + SI_cc * pOI(i) * pBI(i) + SI_bc * pIE(1) * pBI(i) ) ; % Complete ODE from file
        pOB(i+1) = min(pOB(i) + dt_th * dpOB, wmax_E); % Apply ceiling

        dpBB = p0*S*rB*rB + pBB(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( (NO + NB) * W^2 ) + ... 
               NI * p0 * (SI_fc * pBI(i) * pIE(1) + SI_cc * pBI(i) * pBI(i) + SI_bc * pIE(1) * pBI(i) ) ; % Complete ODE from file
        pBB(i+1) = min(pBB(i) + dt_th * dpBB, wmax_E); % Apply ceiling

        dpUB = p0*S*rU*rB + pUB(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * w^2 ) + ...  
               NI * p0 * (SI_fc * pUI(i) * pIE(1) + SI_cc * pUI(i) * pBI(i) + SI_bc * pIE(1) * pBI(i) ) ; % Complete ODE from file
        pUB(i+1) = min(pUB(i) + dt_th * dpUB, wmax_E); % Apply ceiling
       
        % ---------------------------------------------
        % pre-syn population: U 
        dpAU = p0*S*rA*rU + pAU(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * W * w ) + ...  
               NI * p0 * (SI_fc * pAI(i) * pIE(1) + SI_cc * pAI(i) * pUI(i) + SI_bc * pIE(1) * pUI(i) ) ; % Complete ODE from file
        pAU(i+1) = min(pAU(i) + dt_th * dpAU, wmax_E); % Apply ceiling

        dpOU = p0*S*rO*rU + pOU(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * W * w ) + ... 
               NI * p0 * (SI_fc * pOI(i) * pIE(1) + SI_cc * pOI(i) * pUI(i) + SI_bc * pIE(1) * pUI(i) ) ; % Complete ODE from file
        pOU(i+1) = min(pOU(i) + dt_th * dpOU, wmax_E); % Apply ceiling

        dpBU = p0*S*rB*rU + pBU(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * W * w ) + ...  
               NI * p0 * (SI_fc * pBI(i) * pIE(1) + SI_cc * pBI(i) * pUI(i) + SI_bc * pIE(1) * pUI(i) ) ; % Complete ODE from file
        pBU(i+1) = min(pBU(i) + dt_th * dpBU, wmax_E); % Apply ceiling

        dpUU = p0*S*rU*rU + pUU(i)*(SF + p0*SB) + ...
               (S_cc + S_fc + S_bc) * p0 * ( NE * w^2 ) + ...  
               NI * p0 * (SI_fc * pUI(i) * pIE(1) + SI_cc * pUI(i) * pUI(i) + SI_bc * pIE(1) * pUI(i) ) ; % Complete ODE from file
        pUU(i+1) = min(pUU(i) + dt_th * dpUU, wmax_E); % Apply ceiling

        % ---------------------------------------------
        % E->I weights (using constraint approach)
        dpAI = - ( (pAA(i+1)-pAA(i))*NA + (pAO(i+1)-pAO(i))*NO + (pAB(i+1)-pAB(i))*NB + (pAU(i+1)-pAU(i))*NU )*rE_bar/(rI*NI); % Rate of change to maintain rE_bar
        % pAI(i+1) = pAI(i) + dt_th * dpAI; % This assumes pAI adjusts instantly - check validity
        pAI(i+1) = pAI(i) + dpAI; % This assumes pAI adjusts instantly - check validity
        % Apply floors/ceilings to EI weights if necessary (e.g., wmax_I)

        dpOI = - ( (pOA(i+1)-pOA(i))*NA + (pOO(i+1)-pOO(i))*NO + (pOB(i+1)-pOB(i))*NB + (pOU(i+1)-pOU(i))*NU )*rE_bar/(rI*NI); % Check cluster indices (A->O vs O->A)
        pOI(i+1) = pOI(i) + dpOI;

        dpBI = - ( (pBA(i+1)-pBA(i))*NA + (pBO(i+1)-pBO(i))*NO + (pBB(i+1)-pBB(i))*NB + (pBU(i+1)-pBU(i))*NU )*rE_bar/(rI*NI); % Check cluster indices (A->O vs O->A)
        pBI(i+1) = pBI(i) + dpBI;

        dpUI = - ( (pUA(i+1)-pUA(i))*NA + (pUO(i+1)-pUO(i))*NO + (pUB(i+1)-pUB(i))*NB + (pUU(i+1)-pUU(i))*NU )*rE_bar/(rI*NI); % Check cluster indices (A->O vs O->A)
        pUI(i+1) = pUI(i) + dpUI;

    end
    fprintf('ODE simulation finished.\n');

    % Package results
    ode_results.time = time_th;
    ode_results.pAA = pAA; ode_results.pOA = pOA; ode_results.pBA = pBA; ode_results.pUA = pUA;
    ode_results.pAO = pAO; ode_results.pOO = pOO; ode_results.pBO = pBO; ode_results.pUO = pUO;
    ode_results.pAB = pAB; ode_results.pOB = pOB; ode_results.pBB = pBB; ode_results.pUB = pUB;
    ode_results.pAU = pAU; ode_results.pOU = pOU; ode_results.pBU = pBU; ode_results.pUU = pUU;
    ode_results.pAI = pAI; ode_results.pOI = pOI; ode_results.pBI = pBI; ode_results.pUI = pUI;
end