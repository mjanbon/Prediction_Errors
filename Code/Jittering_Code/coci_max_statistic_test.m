function stats = coci_max_statistic_test(observed, nullMaps, alpha)
%% MAXIMUM-STATISTIC FWER TEST FOR CoCI TIME-TIME MATRICES
% Uses a two-sided maximum-absolute-statistic correction across all time
% pairs in one electrode-pair result.

if nargin < 3 || isempty(alpha), alpha = 0.05; end
if isempty(nullMaps) || size(nullMaps,1) ~= size(observed,1) || ...
        size(nullMaps,2) ~= size(observed,2)
    error('Observed and permutation CoCI matrices have incompatible sizes.');
end

nPerm = size(nullMaps,3);
observed = double(observed);
nullMaps = double(nullMaps);

% Match the observed valid tests to locations that are finite in every null.
valid = isfinite(observed) & all(isfinite(nullMaps),3);
maxNull = nan(1,nPerm);
for p = 1:nPerm
    values = abs(nullMaps(:,:,p));
    values = values(valid);
    if ~isempty(values), maxNull(p) = max(values); end
end

validNull = isfinite(maxNull);
if ~any(validNull)
    error('No finite permutation maximum statistics were produced.');
end

observedAbs = abs(observed);
pValues = nan(size(observed));
for t1 = 1:size(observed,1)
    for t2 = 1:size(observed,2)
        if valid(t1,t2)
            pValues(t1,t2) = ...
                (1 + sum(maxNull(validNull) >= observedAbs(t1,t2))) / ...
                (sum(validNull) + 1);
        end
    end
end

stats.method = 'maximumStatistic';
stats.correctionScope = 'timeTime';
stats.tail = 'twoSidedAbsolute';
stats.alpha = alpha;
stats.nPerm = nPerm;
stats.validTests = valid;
stats.maxNull = maxNull;
stats.pValuesFWER = pValues;
stats.sigMaskFWER = pValues <= alpha;

ordered = sort(maxNull(validNull));
k = ceil((1-alpha) * (numel(ordered)+1));
if k > numel(ordered)
    stats.thresholdFWER = Inf;
else
    stats.thresholdFWER = ordered(k);
end
end
