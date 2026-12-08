function Xi = Cal_eigenvector_centrality(G)
% CAL_EIGENVECTOR_CENTRALITY Compute eigenvector centrality on the unweighted bus graph.
% G is an undirected graph whose nodes follow the desired bus order.
Xi = centrality(G,'eigenvector');
end
