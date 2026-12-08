function params = three_machine_3()
% THREE_MACHINE_3 Parameters for three synchronous machines on three buses.
% The reduced state contains three frequency and two angle deviations.

params.n_bus = 3;

% Inertia and damping are ordered by machine.
params.M = ones(3,1);
params.D = [1.65; 0.77; 0.23];
% Couplings follow the branch order (1-2, 2-3, 1-3).
params.K = [1.00; 1.60; 0.55];
params.R = [1 0 1; -1 1 0; 0 -1 -1];

% Reduced angle coordinates and the frequency-state projector.
params.Q = [1/sqrt(2), 1/sqrt(6); -1/sqrt(2), 1/sqrt(6); 0, -2/sqrt(6)];
params.P = diag([1 1 1 0 0]);

% Net power injections at equilibrium and initial state deviations.
params.P0 = [0.15; 0.15; -0.30];
params.x0 = zeros(5,1);

% Vary one parameter at a time from the baseline.
params.D1_grid = linspace(1, 4, 100);
params.M1_grid = linspace(0.8, 2.8, 100);
params.K23_grid = linspace(0.5, 2.5, 100);

% Apply the pulse separately at each generator.
params.DeltaP = 0.1;
params.pulse_duration = 0.5;

% Simulation sampling and integrator settings.
params.t_end = 25;
params.dt = 0.01;
params.t = 0:params.dt:params.t_end;
params.ode_options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'MaxStep', params.dt);
end
