function Xi = Cal_abs_power_injection(genBus, Pg, Pd)
% CAL_ABS_POWER_INJECTION Compute the magnitude of net active-power injection.
% Pg contains one output per generator and Pd one load per bus.
% genBus gives the bus row index of each output in Pg.
PgBus = accumarray(genBus(:),Pg(:),[numel(Pd),1],@sum,0);
Xi = abs(PgBus - Pd(:));
end
