function stats = cmi_max_statistic_test(cmi, cmiPerm, alpha, correctionScope)
% CMI_MAX_STATISTIC_TEST One-sided permutation inference for CMI.
% cmi: electrodes x time; cmiPerm: electrodes x time x permutations.
% 'time' controls the time family separately for each electrode (default).
% 'timeElectrodes' uses one family spanning all electrodes and time points.
% Neither option corrects across flies or different analysis configurations.
% Reuses the synchronized, within-condition permutations saved by the CMI
% estimator. It can also be applied directly to existing CMI/CMI_perm arrays.
if nargin < 3 || isempty(alpha), alpha = 0.05; end
if nargin < 4 || isempty(correctionScope), correctionScope = 'time'; end
correctionScope = validatestring(correctionScope, {'time','timeElectrodes'});
validateattributes(alpha, {'numeric'}, {'scalar','>',0,'<',1});
if isempty(cmiPerm) || size(cmiPerm,1) ~= size(cmi,1) || size(cmiPerm,2) ~= size(cmi,2)
    error('cmi_max_statistic_test:dimensions', ...
        'CMI_perm must contain permutations with the same electrode/time dimensions as CMI.');
end

nPerm = size(cmiPerm,3);
% Saved nulls are single precision. Round the observed statistic to the same
% precision so equal statistics remain ties, rather than false exceedances.
observed = double(cast(cmi, 'like', cmiPerm));
null = double(cmiPerm);
valid = isfinite(observed) & all(isfinite(null),3);
stats.method = 'maximumStatistic';
stats.correctionScope = correctionScope;
stats.alpha = alpha;
stats.nPerm = nPerm;
stats.validTests = valid;
stats.pValuesUncorrected = (1 + sum(null >= observed,3)) / (nPerm + 1);
stats.pValuesUncorrected(~valid) = NaN;
stats.sigMaskUncorrected = stats.pValuesUncorrected <= alpha;
stats.pValuesFWER = nan(size(cmi));
stats.thresholdFWER = nan(size(cmi,1),1);

if strcmp(correctionScope,'time')
    stats.maxNull = nan(size(cmi,1),nPerm);
    for ch = 1:size(cmi,1)
        if ~any(valid(ch,:)), continue; end
        samples = reshape(null(ch,valid(ch,:),:),[],nPerm);
        maxima = max(samples,[],1);
        stats.maxNull(ch,:) = maxima;
        stats.pValuesFWER(ch,valid(ch,:)) = ...
            (1 + sum(maxima >= observed(ch,valid(ch,:)).',2)).' / (nPerm + 1);
        stats.thresholdFWER(ch) = criticalValue(maxima,alpha);
    end
else
    stats.maxNull = nan(1,nPerm);
    if any(valid(:))
        samples = reshape(null,[],nPerm);
        maxima = max(samples(valid(:),:),[],1);
        stats.maxNull = maxima;
        values = observed(valid);
        stats.pValuesFWER(valid) = (1 + sum(maxima >= values(:),2)) / (nPerm + 1);
        stats.thresholdFWER(any(valid,2)) = criticalValue(maxima,alpha);
    end
end
stats.sigMaskFWER = stats.pValuesFWER <= alpha;
end

function threshold = criticalValue(maxima,alpha)
% Finite-permutation version of the (1-alpha) quantile. With too few
% permutations, no observation can reach alpha: return an infinite cutoff.
ordered = sort(maxima);
k = ceil((1-alpha) * (numel(maxima)+1));
if k > numel(maxima)
    threshold = Inf;
else
    threshold = ordered(k);
end
end
