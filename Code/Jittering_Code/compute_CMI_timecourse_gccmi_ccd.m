function [cmi,pooledMI,keptTrials,conditionLabelsUsed] = compute_CMI_timecourse_gccmi_ccd(data,surprise,conditionLabels,validTrials,minTrialsPerCondition)
%% COMPUTE CMI TIMECOURSES USING GCCMI_CCD
%
% This function contains the actual Robin Ince GCMI call:
%
%   gccmi_ccd(response, surprise, condition, nConditions)
%
% Inputs:
%   data
%       channels x timepoints x trials ERP data.
%
%   surprise
%       trials x 1 continuous surprise values.
%
%   conditionLabels
%       trials x 1 labels for the discrete variable being conditioned on.
%       For the main jitter analysis this is usually number of preceding
%       standards, optionally combined with physical stimulus identity.
%
%   validTrials
%       trials x 1 logical vector selecting trials for this analysis.
%
%   minTrialsPerCondition
%       Conditions with fewer than this many trials are excluded.
%
% Outputs:
%   cmi
%       channels x timepoints matrix of:
%       I(response ; surprise | condition)
%
%   pooledMI
%       channels x timepoints matrix returned as the second output of
%       gccmi_ccd. This is the pooled MI after condition-wise copula
%       normalization.
%
%   keptTrials
%       trials x 1 logical vector showing which original trials survived
%       filtering.
%
%   conditionLabelsUsed
%       condition labels for the kept trials.
%
% This is the natural place to add permutation testing later: shuffle the
% surprise vector within or across condition labels, rerun the same inner
% loop, and compare the observed cmi to the null distribution.

%% ---------------- KEEP VALID CONDITIONS ----------------

surprise = surprise(:);
conditionLabels = conditionLabels(:);
validTrials = validTrials(:);

keptTrials = validTrials & ~isnan(surprise) & conditionLabels ~= "";

labels = unique(conditionLabels(keptTrials));
for labelInd = 1:numel(labels)
    thisLabel = labels(labelInd);
    thisMask = keptTrials & conditionLabels == thisLabel;
    if sum(thisMask) < minTrialsPerCondition
        keptTrials(thisMask) = false;
    end
end

conditionLabelsUsed = conditionLabels(keptTrials);
surpriseUsed = surprise(keptTrials);
dataUsed = data(:,:,keptTrials);

if numel(unique(conditionLabelsUsed)) < 1 || isempty(surpriseUsed)
    cmi = nan(size(data,1),size(data,2));
    pooledMI = nan(size(data,1),size(data,2));
    return
end

%% ---------------- ENCODE CONDITIONS FOR GCCMI ----------------

% gccmi_ccd expects condition labels to be integers from 0 to nConditions-1.
[~,~,conditionCodes] = unique(conditionLabelsUsed);
conditionCodes = conditionCodes - 1;

%% ---------------- CHANNEL x TIME CMI ----------------

nChannels = size(dataUsed,1);
nTimepoints = size(dataUsed,2);

cmi = nan(nChannels,nTimepoints);
pooledMI = nan(nChannels,nTimepoints);

for ch = 1:nChannels
    disp(['  Channel ',num2str(ch),' / ',num2str(nChannels)])

    for tIdx = 1:nTimepoints
        response = squeeze(dataUsed(ch,tIdx,:));

        % Remove NaNs at this timepoint. The condition labels are recoded
        % afterwards so that the gccmi_ccd label numbering remains compact.
        ok = ~isnan(response) & ~isnan(surpriseUsed);
        if sum(ok) < minTrialsPerCondition
            continue
        end

        [~,~,condThisTimepoint] = unique(conditionCodes(ok));
        condThisTimepoint = condThisTimepoint - 1;

        [cmi(ch,tIdx),pooledMI(ch,tIdx)] = gccmi_ccd( ...
            response(ok), ...
            surpriseUsed(ok), ...
            condThisTimepoint, ...
            max(condThisTimepoint)+1);
    end
end
end
