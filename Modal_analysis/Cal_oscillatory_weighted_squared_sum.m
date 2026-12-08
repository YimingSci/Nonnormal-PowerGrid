function Xi = Cal_oscillatory_weighted_squared_sum(A, P, busOrder)
% CAL_OSCILLATORY_WEIGHTED_SQUARED_SUM Weight squared amplitudes by |lambda|.
% A, P, and busOrder are the outputs of Build_model.

previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'Dependency'));

[V,lambda,frequencyRows,modes] = oscillatory_modes(A,P,busOrder);
frequencyPower = abs(V(frequencyRows,modes)).^2;
Xi = frequencyPower*abs(lambda(modes));
end
