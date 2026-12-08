function Xi = Cal_closeness(G)
% CAL_CLOSENESS Compute unweighted closeness from graph shortest-path distances.
% G is an undirected graph whose nodes follow the desired bus order.
Xi = centrality(G,'closeness');
end
