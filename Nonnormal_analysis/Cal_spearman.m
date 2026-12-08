function rho = Cal_spearman(Ni, Xi, busMask)
% CAL_SPEARMAN Spearman rank correlation between Ni and a nodal metric Xi.
% Ni and Xi contain paired values in the same bus order. The optional
% logical busMask identifies the buses included in the calculation.
%
% Example:
%   Ni = [0.12; 0.28; 0.28; 0.45];
%   Xi = [2; 1; 3; 4];
%   rho = Cal_spearman(Ni,Xi);

validateattributes(Ni, {'numeric'}, {'vector','real'});
validateattributes(Xi, {'numeric'}, {'vector','real','numel',numel(Ni)});
if nargin < 3
    busMask = true(numel(Ni),1);
else
    validateattributes(busMask, {'logical'}, {'vector','numel',numel(Ni)});
end
Ni = Ni(:);
Xi = Xi(:);

% Retain matched pairs with finite values.
valid = busMask(:) & isfinite(Ni) & isfinite(Xi);
if nnz(valid) < 2
    rho = NaN;
    return
end

% Rank each variable independently. Tied values receive their mean rank.
rN = averageRanks(Ni(valid));
rX = averageRanks(Xi(valid));

% Spearman rho is the Pearson correlation of the two rank vectors.
rN = rN - mean(rN);
rX = rX - mean(rX);
denominator = norm(rN)*norm(rX);
if denominator == 0
    rho = NaN;
else
    rho = (rN.'*rX)/denominator;
end
end

function ranks = averageRanks(values)
% Group equal values and average the sorted positions within each group.
[~,order] = sort(values);
[~,~,group] = unique(values(order));
meanRank = accumarray(group,(1:numel(values)).',[],@mean);
ranks = zeros(size(values));
ranks(order) = meanRank(group);
end
