function X = Simulate_time_domain(model, x0, t, solverName, options, switchTimes, u)
% SIMULATE_TIME_DOMAIN Integrate a nonlinear swing/Kuramoto network.
%
% The power from node i to j is K(i,j)*sin(theta(i)-theta(j)-gamma(i,j)).
% The equations use changes in these power flows from the equilibrium:
%   M.*domega = u_g - deltaFlow_g - Dg.*omega    (generators)
%   Dl.*omega_l = u_l - deltaFlow_l             (dynamic loads)
%   0 = u_alg - deltaFlow_alg                   (algebraic nodes)
% Nodes outside these sets are fixed at their equilibrium angles.
%
% Network parameters:
%   model.K       Coupling magnitudes, in per unit of system power.
%   model.gamma   Coupling phase shifts (rad).
%   model.theta0  Equilibrium node angles (rad).
%   model.g       Generator node indices, in frequency-state order.
%   model.ell     Dynamic load node indices, in the order of Dl.
%   model.alg     Algebraic node indices. Use [] for absent node types.
%   model.M       Generator inertia coefficients, one per generator.
%   model.Dg      Generator damping coefficients, one per generator.
%   model.Dl      Load frequency coefficients, one per dynamic load.
%   model.Q       Map from angle coordinates to angle deviations at
%                 [g;ell]. Use identity for individual angles or a
%                 full-column-rank basis for relative angles.
%
% Simulation parameters:
%   x0            Initial [generator frequency deviations (rad/s);
%                 angle coordinates (rad)].
%   t             Increasing output times (s), including start and end.
%   solverName    'ode45' or the stiff solver 'ode15s'.
%   options       Solver settings from odeset.
%   switchTimes   Input change times inside (t(1),t(end)). Use [] for
%                 constant input or a free response.
%   u             One column of node power changes (pu) per interval.
%   X             Sampled states, one row per output time.

validateattributes(x0, {'numeric'}, {'vector','real','finite','nonempty'});
validateattributes(t, {'numeric'}, {'vector','real','finite','increasing'});
if numel(t) < 2
    error('Simulate_time_domain:TimeGrid','Provide at least two output times.');
end
validateattributes(switchTimes, {'numeric'}, {'2d','real','finite'});
if ~isempty(switchTimes)
    validateattributes(switchTimes, {'numeric'}, {'vector','increasing'});
end
validateattributes(u, {'numeric'}, ...
    {'2d','real','finite','nrows',numel(model.theta0),'ncols',numel(switchTimes)+1});

% Select the time integrator.
solverName = validatestring(solverName, {'ode45','ode15s'});
switch solverName
    case 'ode45'
        integrate = @ode45;
    case 'ode15s'
        integrate = @ode15s;
end

t = t(:);
state = x0(:);
edges = [t(1); switchTimes(:); t(end)];
if any(diff(edges) <= 0)
    error('Simulate_time_domain:SwitchTimes', ...
        'Switch times must lie strictly between the first and last output times.');
end

% Restart integration at each input discontinuity; sample the continuous
% state on the requested output grid, including any switch times in t.
X = zeros(numel(t),numel(state));
X(1,:) = state.';
for j = 1:size(u,2)
    startTime = edges(j);
    endTime = edges(j+1);
    input = u(:,j);
    solution = integrate(@(~,x) network_rhs(x,input,model),[startTime,endTime],state,options);
    rows = t > startTime & t <= endTime;
    if any(rows)
        X(rows,:) = deval(solution,t(rows)).';
    end
    state = deval(solution,endTime);
end
end

function dxdt = network_rhs(x, u, model)
g = model.g(:);
ell = model.ell(:);
alg = model.alg(:);
dynamic = [g;ell];
nGen = numel(g);
omega = x(1:nGen);
theta0 = model.theta0(:);
theta = theta0;
theta(dynamic) = theta0(dynamic) + model.Q*x(nGen+1:end);
angle0 = theta0 - theta0.' - model.gamma;

% Work with changes from the equilibrium power flows.
flow0 = sin(angle0);
netPower = @(angles) u(:) - sum(model.K.* ...
    (sin(angles-angles.'-model.gamma)-flow0),2);
power = netPower(theta);

% Restore power balance at the algebraic nodes by Newton iteration.
for step = 1:30
    if isempty(alg) || norm(power(alg),inf) < 1e-12
        break
    end
    weights = model.K.*cos(theta-theta.'-model.gamma);
    L = diag(sum(weights,2)) - weights;
    theta(alg) = theta(alg) + L(alg,alg)\power(alg);
    power = netPower(theta);
end
if ~isempty(alg) && norm(power(alg),inf) >= 1e-9
    error('Simulate_time_domain:PowerBalance','Algebraic power balance did not converge.');
end

omegaLoad = power(ell)./model.Dl(:);
omegaDot = (power(g) - model.Dg(:).*omega)./model.M(:);
angleDot = model.Q\[omega;omegaLoad];
dxdt = [omegaDot;angleDot];
end
