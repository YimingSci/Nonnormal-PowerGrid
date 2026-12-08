function Xi = Cal_oscillatory_squared_sum(A, P, busOrder)
% CAL_OSCILLATORY_SQUARED_SUM Sum squared frequency amplitudes by bus.
% A, P, and busOrder are the outputs of Build_model.

previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'Dependency'));

[V,~,frequencyRows,modes] = oscillatory_modes(A,P,busOrder);
Xi = sum(abs(V(frequencyRows,modes)).^2,2);
end
