function [individual, allocated, frequencyHz, initialRate] = Cal_modal_attribution(A, P, x0)
% CAL_MODAL_ATTRIBUTION Shares of the initial frequency-energy rate.
% A and P are the outputs of Build_model. The default initial state is
% the unit eigenvector of C_omega with the largest eigenvalue.
% individual and allocated are signed percentages for each physical mode.

validateattributes(A, {'numeric'}, {'2d','square','real','finite','nonempty'});
n = size(A,1);
validateattributes(P, {'numeric'}, {'size',[n n],'real','finite'});
frequencyRows = find(diag(P) == 1);
if isempty(frequencyRows) || ~isequal(P,sparse(frequencyRows,frequencyRows,1,n,n))
    error('Cal_modal_attribution:InvalidProjection', ...
        'P must be a nonempty coordinate projection onto the frequency states.');
end

% For E_omega = x.'*P*x, the initial rate is 2*x0.'*C_omega*x0.
C_omega = (A.'*P + P*A)/2;
if nargin < 3
    [U,mu] = eig(full(C_omega),'vector');
    [~,leading] = max(mu);
    x0 = U(:,leading);
else
    validateattributes(x0, {'numeric'}, {'vector','numel',n,'real','finite'});
    x0 = x0(:);
end
initialRate = 2*(x0.'*C_omega*x0);
if abs(initialRate) <= 2*n*eps(norm(C_omega,1))*norm(x0)^2
    error('Cal_modal_attribution:ZeroRate', ...
        'Percentage shares are undefined for zero initial frequency-energy rate.');
end

% Project the modal decomposition and its time derivative onto frequency.
[V,lambda] = eig(full(A),'vector');
previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'Dependency'));

[frequencyHz,S] = modal_groups(lambda);
c = V\x0;
F = V(frequencyRows,:);
Y = real((F.*c.')*S);
D = real((F.*(lambda.*c).')*S);

% The within-group rate includes each mode's own term and interference
% between members of a conjugate pair.
individualRate = 2*sum(Y.*D,1).';

% Split each cross-group interaction equally between its two groups.
% For group g, its allocated rate is the sum over h ~= g of
% Y_g.'*D_h + D_g.'*Y_h. Subtract the diagonal term from the row sum.
allocatedRate = Y.'*sum(D,2) + D.'*sum(Y,2) - individualRate;

individual = 100*individualRate/initialRate;
allocated = 100*allocatedRate/initialRate;
end
