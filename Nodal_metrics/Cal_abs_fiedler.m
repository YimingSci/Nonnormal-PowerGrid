function Xi = Cal_abs_fiedler(fromBus, toBus, X, nBus)
% CAL_ABS_FIEDLER Compute absolute components of the weighted Laplacian mode.
% Branch endpoints are bus row indices. Parallel branch weights add.
fromBus = fromBus(:);
toBus = toBus(:);
w = 1./max(abs(X(:)),1e-6);
W = sparse([fromBus;toBus],[toBus;fromBus],[w;w],nBus,nBus);
L = spdiags(sum(W,2),0,nBus,nBus) - W;

% Find the smallest positive Laplacian eigenvalue above numerical zero.
if nBus <= 31
    [U,lambda] = eig(full(L),'vector');
else
    [U,lambda] = eigs(L,31,'smallestabs','Tolerance',1e-12);
    lambda = diag(lambda);
    if ~any(lambda > 1e-8)
        [U,lambda] = eig(full(L),'vector');
    end
end
[lambda,order] = sort(real(lambda),'ascend');
first = find(lambda > 1e-8,1);
Xi = nan(nBus,1);
if ~isempty(first)
    Xi = abs(U(:,order(first)));
end
end
