function Xi = Cal_modal_squared_sum(V, frequencyRows)
% CAL_MODAL_SQUARED_SUM Sum squared frequency amplitudes across Jacobian modes.
% V contains full-state right eigenvectors, one column per mode.
% frequencyRows lists one state row per bus, in the desired output order.
% Include both members of each conjugate pair.
V = V./vecnorm(V,2,1);
Xi = sum(abs(V(frequencyRows(:),:)).^2,2);
end
