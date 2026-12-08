function Xi = Cal_dominant_frequency_component(A, P, busOrder)
% CAL_DOMINANT_FREQUENCY_COMPONENT Frequency amplitudes of the dominant mode.
% A, P, and busOrder are the outputs of Build_model.
% Each returned amplitude corresponds to one entry of busOrder.

previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'Dependency'));

[V,lambda,frequencyRows] = oscillatory_modes(A,P,busOrder);
% Select the eigenvalue with the largest real part from the full spectrum.
[~,dominant] = max(real(lambda));
Xi = abs(V(frequencyRows,dominant));
end
