function result = Simulate_europe()
% SIMULATE_EUROPE Nonlinear response to the configured power losses.
%
% For detailed application, methodology, and case studies, please refer to:
%   * "Nonnormal frequency dynamics in renewable-rich power grids"
%     Y. Wang, A. N. Montanari, and A. E. Motter
%     (submitted for publication)
%
% Please cite the above article if you use this code in your research.
%
% -------------------------------------------------------------------------
% Copyright (C) 2025-2026  Y. Wang, A. N. Montanari & A. E. Motter
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software Foundation,
% Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
%
% Last modified by Y. Wang on 2026-12-08

here = fileparts(mfilename('fullpath'));
previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(here,'Dependency'));
data = load(fullfile(here,'..','Data','europe_3809.mat'),'pant');
grid = data.pant;

dt = 0.001;
sampleEvery = 10;
nSteps = 5000;

% Prepare the pre-disturbance operating point in the original bus order.
baseMVA = 100;
busID = grid.bus(:,1);
nBus = numel(busID);
producing = grid.gen(:,2) > 0;
genBus = grid.gen(producing,1);
[genFound,genRows] = ismember(genBus,busID);
assert(all(genFound) && numel(unique(genRows)) == numel(genRows), ...
    'Expected one producing unit per generator bus.');
loadRows = setdiff((1:nBus).',genRows);
nGen = numel(genRows);
P0 = -grid.bus(:,3)/baseMVA;
P0(genRows) = P0(genRows) + grid.gen(producing,2)/baseMVA;
P0 = P0 - mean(P0);

[found,ends] = ismember(grid.branch(:,1:2),busID);
assert(all(found(:)),'Unknown branch endpoint.');
nLine = size(ends,1);
line = (1:nLine).';
E = sparse([ends(:,1);ends(:,2)],[line;line], ...
    [ones(nLine,1);-ones(nLine,1)],nBus,nLine);
b = 1./grid.branch(:,4);
Ybus = conj(E*spdiags(-1i*b,0,nLine,nLine)*E.');
[~,theta0,iterations] = NRsolver(Ybus,ones(nBus,1),zeros(nBus,1), ...
    -P0,zeros(nBus,1),[],9,1e-11,1000);
assert(iterations < 1000,'The operating-point solver did not converge.');

% Apply power losses.
faultBus = [3335;3159;3324;3036;3704;2537];
powerLossMW = [355;917;550;23;34;37.5];
[found,faultRows] = ismember(faultBus,genBus);
Pgen = P0(genRows);
Pgen(faultRows(found)) = Pgen(faultRows(found)) - powerLossMW(found)/baseMVA;
Pload = P0(loadRows);

% Radau5 uses the state order [omega_gen; theta_gen; theta_load].
E = E([genRows;loadRows],:);
M = grid.gen_inertia(producing);
Dg = grid.gen_prim_ctrl(producing) + grid.load_freq_coef(genRows);
Dl = grid.load_freq_coef(loadRows);
omega = zeros(nGen,1);
thetaGen = theta0(genRows);
thetaLoad = theta0(loadRows);
nSamples = nSteps/sampleEvery;
omegaHistory = zeros(nGen,nSamples);
thetaHistory = zeros(nGen,nSamples);
for step = 1:nSteps
    y = Radau5(omega,thetaGen,thetaLoad,M,Dg,Dl,Pgen,Pload,E,b,dt,14,1e-6);
    omega = y(1:nGen);
    thetaGen = y(nGen+1:2*nGen);
    thetaLoad = y(2*nGen+1:end);
    if mod(step,sampleEvery) == 0
        sample = step/sampleEvery;
        omegaHistory(:,sample) = omega;
        thetaHistory(:,sample) = thetaGen;
    end
end

result.time = (sampleEvery:sampleEvery:nSteps)*dt;
result.generatorBus = genBus;
result.omega = omegaHistory;       % Angular frequency deviation (rad/s).
result.theta = thetaHistory;       % Generator phase angle (rad).
[~,faultBusRows] = ismember(faultBus,busID);
result.disturbance = table(faultBus,grid.bus_country(faultBusRows),powerLossMW,found, ...
    'VariableNames',{'BusID','Country','PowerLossMW','Applied'});
end
