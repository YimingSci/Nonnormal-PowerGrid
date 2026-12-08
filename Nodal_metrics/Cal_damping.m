function Xi = Cal_damping(genBus, Dg, Dl)
% CAL_DAMPING Sum generator damping and the load contribution at each bus.
% Dg contains one coefficient per unit; Dl contains one per bus.
% genBus gives the bus row index of each generator coefficient in Dg.
Xi = accumarray(genBus(:),Dg(:),[numel(Dl),1],@sum,0) + Dl(:);
end
