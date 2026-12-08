function Xi = Cal_pagerank(G)
% CAL_PAGERANK Compute PageRank on the unweighted bus graph.
% G is an undirected graph whose nodes follow the desired bus order.
Xi = centrality(G,'pagerank');
end
