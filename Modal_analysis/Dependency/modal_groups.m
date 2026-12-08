function [frequencyHz, S] = modal_groups(lambda)
% Group the eigenvalues of a real Jacobian by conjugate pairs or real modes.
tol = 1e-12;
positive = find(imag(lambda) > tol);
[~,order] = sort(imag(lambda(positive)));
positive = positive(order);
negative = find(imag(lambda) < -tol);
realModes = find(abs(imag(lambda)) <= tol);
[~,order] = sort(real(lambda(realModes)),'descend');
realModes = realModes(order);

representatives = [positive; realModes];
frequencyHz = [abs(imag(lambda(positive)))/(2*pi); zeros(numel(realModes),1)];
if nargout < 2
    return
end

% Each column of S sums the eigenvectors in one physical mode.
group = zeros(numel(lambda),1);
group(representatives) = (1:numel(representatives)).';
for k = 1:numel(positive)
    [gap,j] = min(abs(lambda(negative) - conj(lambda(positive(k)))));
    if isempty(j) || gap > 1e-7*max(1,abs(lambda(positive(k))))
        error('Modal_analysis:UnpairedEigenvalue','Could not match a conjugate eigenvalue.');
    end
    group(negative(j)) = k;
    negative(j) = [];
end
if ~isempty(negative)
    error('Modal_analysis:UnpairedEigenvalue','Could not match a conjugate eigenvalue.');
end
S = sparse((1:numel(lambda)).',group,1,numel(lambda),numel(representatives));
end
