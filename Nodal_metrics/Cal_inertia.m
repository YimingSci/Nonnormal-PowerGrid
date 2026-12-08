function Xi = Cal_inertia(genBus, M, nBus)
% CAL_INERTIA Sum generator inertia coefficients at each bus.
% genBus contains bus row indices; M contains one coefficient per unit.
Xi = accumarray(genBus(:),M(:),[nBus,1],@sum,0);
end
