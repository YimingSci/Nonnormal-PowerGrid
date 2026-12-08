function [deltaLambda, Ni] = Cal_nonnormal(A, P, busOrder, numModes)
% CAL_NONNORMAL Global nonnormality factor and nodal frequency indices.
% A, P, and busOrder are the outputs of Build_model. The frequency states
% come first, and Ni(i) corresponds to busOrder(i).
%
% Example:
%   [A,P,busOrder] = Build_model([1 -1; -1 1],1,1,0.2,0.5);
%   [deltaLambda,Ni] = Cal_nonnormal(A,P,busOrder);
%   disp(table(busOrder,Ni));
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

validateattributes(A, {'numeric'}, {'2d','square','real','finite','nonempty'});
n = size(A,1);
validateattributes(P, {'numeric'}, {'size',[n n],'real','finite'});
validateattributes(busOrder, {'numeric'}, {'vector','nonempty','integer','positive'});
nBus = numel(busOrder);
if nBus > n || numel(unique(busOrder)) ~= nBus
    error('Cal_nonnormal:InvalidBusOrder','Provide one distinct bus index per frequency state.');
end
expectedP = spdiags([ones(nBus,1); zeros(n-nBus,1)],0,n,n);
if ~isequal(P,expectedP)
    error('Cal_nonnormal:InvalidProjection','P must select the first numel(busOrder) states.');
end
if nargin < 4
    numModes = n;
else
    validateattributes(numModes, {'numeric'}, {'scalar','integer','finite','>=',0});
end

% Compare the largest instantaneous state growth rate with the largest
% asymptotic modal growth rate. Clip negative roundoff in their difference.
As = (A + A.')/2;
spectralAbscissa = max(real(eig(full(A))));
numericalAbscissa = max(eig(full(As)));
deltaLambda = max(0,numericalAbscissa - spectralAbscissa);

% For E_omega = x.'*P*x, the derivative is 2*x.'*C_omega*x.
C_omega = (A.'*P + P*A)/2;
[U,lambda] = eig(full(C_omega),'vector');
[lambda,order] = sort(lambda,'descend');

leading = 1:min(numModes,n);

% Eq. (6): N_i = deltaLambda * sum_k lambda_k * u_k(i)^2.
% The symmetric eigensolver returns unit eigenvectors in the columns of U.
frequencyComponents = U(1:nBus,order(leading));
Ni = deltaLambda*((frequencyComponents.^2)*lambda(leading));
end
