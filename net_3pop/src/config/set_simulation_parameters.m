function params_sim = set_simulation_parameters(train_time, sim_time, seed)
    % Defines simulation time, dt, and seed for random number generator.
    % Inputs:
    %   train_time: Training time in seconds (converted to ms)
    %   sim_time: Simulation time in seconds (converted to ms)
    %   seed: (Optional) Seed for random number generator (default = 30)
    %
    % Output:
    %   params_sim: Structure with fields: sim_time, train_time, dt, seed

    % Set default seed to 30 if not provided
    if nargin < 3
        seed = 30;
    end

    params_sim.sim_time = sim_time * 1000.0; % ms
    params_sim.train_time = train_time * 1000.0; % ms 
    params_sim.dt = 0.1; % ms
    params_sim.seed = seed; % Use provided seed or default
end


% function params_sim = set_simulation_parameters(train_time, sim_time)
%     % Defines simulation time, dt, etc.
%     params_sim.sim_time = sim_time * 1000.0; % ms
%     params_sim.train_time = train_time * 1000.0; % ms (Seems unused based on script logic?)
%     params_sim.dt = 0.1; % ms
%     params_sim.seed = -30; % Default seed, can be overridden
% end