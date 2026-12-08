function [V,lambda,frequencyRows,modes] = oscillatory_modes(A, P, busOrder)
% Validate the frequency-state projection and form a normalized modal basis.
validateattributes(A, {'numeric'}, {'2d','square','real','finite','nonempty'});
n = size(A,1);
validateattributes(P, {'numeric'}, {'size',[n n],'real','finite'});
validateattributes(busOrder, {'numeric'}, {'vector','integer','positive','nonempty'});
frequencyRows = find(diag(P) == 1);
if numel(frequencyRows) ~= numel(busOrder) || ...
        ~isequal(P,sparse(frequencyRows,frequencyRows,1,n,n))
    error('Modal_analysis:InvalidProjection', ...
        'P must select one frequency state per entry in busOrder.');
end

[V,lambda] = eig(full(A),'vector');
V = V./vecnorm(V,2,1);

% Use the positive-imaginary member of each oscillatory conjugate pair.
modes = find(imag(lambda) > 1e-8);
[~,order] = sort(imag(lambda(modes)));
modes = modes(order);
end
