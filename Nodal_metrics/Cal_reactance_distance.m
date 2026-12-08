function Xi = Cal_reactance_distance(fromBus, toBus, X, nBus)
% CAL_REACTANCE_DISTANCE Average reactance-weighted shortest-path distance from each bus.
% Branch endpoints are bus row indices and X contains branch reactances.
% Omit the source bus and unreachable buses from the mean.
weights = max(abs(X(:)),1e-6);
G = graph(fromBus(:),toBus(:),weights,nBus);
d = distances(G);
d(~isfinite(d)) = NaN;
d(1:nBus+1:end) = NaN;
Xi = mean(d,2,'omitnan');
end
