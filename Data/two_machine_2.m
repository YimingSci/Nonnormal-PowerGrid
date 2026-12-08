function params = two_machine_2()
% TWO_MACHINE_2 Parameters for two synchronous machines on two coupled buses.
% The state is [angular frequency deviation 1; angular frequency deviation 2;
% relative rotor angle].

params.n_bus = 2;

% Shared inertia and coupling, with generator-specific damping.
params.M = 1.0;
params.K = 1.0;
params.D1_ref = 0.2;
params.D2 = 1.0;
params.D1_grid = 0.1:0.01:2.0;

% Nonzero-transfer equilibrium (relative angle in radians).
params.delta0 = pi/6;
params.P0 = params.K*sin(params.delta0);
params.K_eff = params.K*cos(params.delta0);
params.x0 = [0; 0; params.delta0];
params.mechanical_power = [params.P0; -params.P0];

% Apply the pulse separately at each generator.
params.DeltaP = 0.1;
params.pulse_duration = 0.5;

% Simulation sampling and integrator settings.
params.t_end = 25;
params.dt = 0.01;
params.t = (0:params.dt:params.t_end).';
params.ode_options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'MaxStep', params.dt);
params.ode_check_options = odeset(params.ode_options, 'RelTol', 1e-12, 'AbsTol', 1e-14);
end
