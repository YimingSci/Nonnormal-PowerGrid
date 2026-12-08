function [A, P, busOrder] = Build_model(L, generatorBuses, M, Dg, Dl)
% BUILD_MODEL Assemble a linear model in frequency and relative-angle states.
% L is the synchronizing Laplacian at a solved operating point. For a
% lossless network, L = E*diag(b.*cos(E.'*theta0))*E.', where E is the
% oriented incidence matrix, b the branch susceptance magnitudes, and
% theta0 the equilibrium angles.
% generatorBuses contains row indices of L. M and Dg give the generator
% inertia and effective damping in that order. Dl gives the frequency
% damping at the remaining buses, in their original row order. Reduce
% algebraic buses before this step so the remaining loads have Dl > 0.
%
% The first numel(busOrder) states are frequency deviations ordered as
% busOrder. The remaining states are relative generator angles. P projects
% onto the frequency states.
%
% Example: [A,P,buses] = Build_model([1 -1; -1 1], 1, 1, 0.2, 0.5);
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

n = size(L,1);
validateattributes(L, {'numeric'}, {'2d','square','real','finite','nonempty'});
validateattributes(generatorBuses, {'numeric'}, ...
    {'vector','integer','positive','<=',n,'nonempty'});
g = generatorBuses(:);
if numel(unique(g)) ~= numel(g)
    error('Build_model:DuplicateGeneratorBus', ...
        'Use one row per generator bus and aggregate colocated machines first.');
end
ell = setdiff((1:n).',g,'stable');
ng = numel(g);
nl = numel(ell);
validateattributes(M, {'numeric'}, {'real','finite','positive','numel',ng});
validateattributes(Dg, {'numeric'}, {'real','finite','nonnegative','numel',ng});
validateattributes(Dl, {'numeric'}, {'real','finite','positive','numel',nl});
M = M(:);
Dg = Dg(:);
Dl = Dl(:);
busOrder = [g; ell];

% Remove uniform rotation from the generator angles.
Q = null(ones(1,ng));
Lgg = L(g,g);
Lgl = L(g,ell);
Llg = L(ell,g);
Lll = L(ell,ell);

% The load equation is Dl.*omega_l = -Llg*theta_g - Lll*theta_l.
% Substituting theta_l into the generator equation gives the two matrices
% below. Each connected component must contain a generator for the load
% block of a positive-weight Laplacian to be invertible.
K = Lgg;
loadFrequencyCoupling = zeros(ng,nl);
if nl > 0
    K = Lgg - Lgl*(Lll\Llg);
    loadFrequencyCoupling = Lgl*(Lll\diag(Dl));
end

% Differentiate the load equation to get omega_l_dot; use Q.'*omega_g
% for the derivative of the relative generator angles.
A = [-diag(Dg./M),  loadFrequencyCoupling./M, -(K*Q)./M; ...
     -Llg./Dl,     -Lll./Dl,                   zeros(nl,ng-1); ...
      Q.',          zeros(ng-1,nl),           zeros(ng-1)];
P = spdiags([ones(n,1); zeros(ng-1,1)],0,n+ng-1,n+ng-1);
end
