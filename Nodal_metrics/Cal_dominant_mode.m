function Xi = Cal_dominant_mode(V, lambda, frequencyRows)
% CAL_DOMINANT_MODE Compute frequency amplitudes of the dominant Jacobian mode.
% V contains full-state right eigenvectors; lambda contains their eigenvalues.
% frequencyRows lists one state row per bus, in the desired output order.
[~,dominant] = max(real(lambda));
v = V(:,dominant)/norm(V(:,dominant));
Xi = abs(v(frequencyRows(:)));
end
