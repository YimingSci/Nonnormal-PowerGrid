function Xi = Cal_betweenness(G)
% CAL_BETWEENNESS Count shortest paths through each bus using unweighted distances.
% G is an undirected graph whose nodes follow the desired bus order.
Xi = centrality(G,'betweenness');
end
