function Xi = Cal_participation_factor(A, P, busOrder)
% CAL_PARTICIPATION_FACTOR Sum modal participation magnitudes by bus.
% A, P, and busOrder are the outputs of Build_model.

previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'Dependency'));

[V,~,frequencyRows,modes] = oscillatory_modes(A,P,busOrder);
Xi = zeros(numel(busOrder),1);
if ~isempty(modes)
    % The rows of W are left eigenvectors. The product V(i,k)*W(k,i)
    % is the state-mode participation, formed without complex conjugation.
    W = V\eye(size(A,1));
    participation = V(frequencyRows,modes).*W(modes,frequencyRows).';
    Xi = sum(abs(participation),2);
end
end
