function frequencyHz = Cal_modal_frequency(A)
% CAL_MODAL_FREQUENCY Frequency in Hz of each physical mode of A.
% A is the Jacobian returned by Build_model. Each complex conjugate pair
% gives one frequency. Each real eigenmode has frequency zero.

validateattributes(A, {'numeric'}, {'2d','square','real','finite','nonempty'});
lambda = eig(full(A),'vector');
previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'Dependency'));

frequencyHz = modal_groups(lambda);
end
