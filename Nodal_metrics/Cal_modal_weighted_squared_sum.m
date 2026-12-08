function Xi = Cal_modal_weighted_squared_sum(V, lambda, frequencyRows)
% CAL_MODAL_WEIGHTED_SQUARED_SUM Sum squared modal frequency amplitudes weighted by eigenvalue magnitude.
% V contains full-state right eigenvectors; lambda contains their eigenvalues.
% frequencyRows lists one state row per bus, in the desired output order.
% Include both members of each conjugate pair.
V = V./vecnorm(V,2,1);
Xi = abs(V(frequencyRows(:),:)).^2*abs(lambda(:));
end
