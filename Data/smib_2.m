function params = smib_2()
% SMIB_2 Parameters for the two-bus single-machine infinite-bus example.
% Bus 1 is the synchronous machine and bus 2 is the fixed infinite bus.
% The dynamic state is [angular frequency deviation; rotor angle deviation].

params.n_bus = 2;

% Swing equation and equilibrium (angle in radians).
params.m = 1;
params.d = 0.2;
params.K = 1;
params.delta0 = pi/6;
params.P0 = params.K*sin(params.delta0);
params.k = params.K*cos(params.delta0);

% Free frequency response.
params.amp = 0.01;
params.x0 = [0; -params.amp];
params.t = 0:0.01:35;
params.ode_options = odeset('RelTol', 1e-11, 'AbsTol', 1e-13, 'MaxStep', 0.01);

% Inertia and damping are varied separately from the same baseline.
params.mass_scan = 0.5:0.1:2;
params.damping_scan = params.d*(params.mass_scan/params.m);

% Power pulse and peak-response sampling.
params.rocof_step = 1e-8;
params.peak_end_time = 25;
params.pulse_sample_count = 101;
params.peak_sample_step = 0.001;
params.peak_check_step = 0.0005;
end
