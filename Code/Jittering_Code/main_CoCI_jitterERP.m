function result = main_CoCI_jitterERP(jitterERPFile, outputDir, flyInd, electrodePair, nPerm, USING_HPC)
%% CONDITIONAL CO-INFORMATION FOR JITTER-ERP DATA
% Computes, for one jitterERP entry and one electrode pair:
%
%   CoCI(t1,t2) = I(X(t1);Q|C) + I(Y(t2);Q|C) - I(X(t1),Y(t2);Q|C)
%
% Q = surprise, C = repetition history + physical colour.
% All valid trials are used; no deviant-only filter is applied.

if nargin < 6 || isempty(USING_HPC), USING_HPC = 0; end

if nargin < 1 || isempty(jitterERPFile)
    if USING_HPC == 1
        jitterERPFile = '/home/mj649/rds/hpc-work/Drosophila_Data/Drosophila_LFP/Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat';
    elseif USING_HPC == 2
        jitterERPFile = '/data/SBBS-PIDProject/Maxime/Drosophila_Data/Drosophila_LFP/Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat';
    else
        jitterERPFile = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
            'Data', 'Drosophila_LFP', ...
            'Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat');
    end
end
if nargin < 2 || isempty(outputDir)
    if USING_HPC == 1
        outputDir = '/home/mj649/rds/hpc-work/Drosophila_Data/Drosophila_LFP/CoCI_Data';
    elseif USING_HPC == 2
        outputDir = '/data/SBBS-PIDProject/Maxime/Drosophila_Data/Drosophila_LFP/CoCI_Data';
    else
        outputDir = fullfile(fileparts(jitterERPFile),'CoCI_Data');
    end
end
if nargin < 3 || isempty(flyInd), flyInd = 1; end
if nargin < 4 || isempty(electrodePair), electrodePair = [1 2]; end
if nargin < 5 || isempty(nPerm), nPerm = 100; end

% USING_HPC = 0: local files relative to this repository.
% USING_HPC = 1: Cambridge paths.
% USING_HPC = 2: QMUL Apocrita paths.
if USING_HPC == 1
    if nargin < 1 || isempty(jitterERPFile)
        jitterERPFile = '/home/mj649/rds/hpc-work/Drosophila_Data/Drosophila_LFP/Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat';
    end
    if nargin < 2 || isempty(outputDir)
        outputDir = '/home/mj649/rds/hpc-work/Drosophila_Data/Drosophila_LFP/CoCI_Data';
    end
elseif USING_HPC == 2
    if nargin < 1 || isempty(jitterERPFile)
        jitterERPFile = '/data/SBBS-PIDProject/Maxime/Drosophila_Data/Drosophila_LFP/Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat';
    end
    if nargin < 2 || isempty(outputDir)
        outputDir = '/data/SBBS-PIDProject/Maxime/Drosophila_Data/Drosophila_LFP/CoCI_Data';
    end
end

% Use the same GCMI toolbox as the existing CMI scripts.
if USING_HPC == 1
    addpath(genpath('/home/mj649/rds/hpc-work/GCMI_master'));
elseif USING_HPC == 2
    addpath(genpath('/data/SBBS-PIDProject/Maxime/GCMI_master'));
else
    addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'GCMI_master')));
end
if ~exist(outputDir,'dir'), mkdir(outputDir); end

S = load(jitterERPFile, 'jitterERP');
J = S.jitterERP(flyInd);
data = double(J.Datas);                         % channel x time x trial

% Trial-level variables aligned with Datas(:,:,trial).
surpriseAll = J.recentStimWindowSurpriseBits(:, ...
    find(J.recentStimWindowTrials == 10, 1));
historyAll = J.trialMeta(:,5);
colourAll = string(J.physicalStimulus(:));

% All valid trials, conditioned on history and colour.
valid = ~isnan(surpriseAll) & ~isnan(historyAll) & colourAll ~= "";
conditionAll = string(historyAll) + "_" + colourAll;

% Drop conditioning bins with too few observations.
minTrialsPerCondition = 5;
for c = unique(conditionAll(valid)).'
    ind = valid & conditionAll == c;
    if sum(ind) < minTrialsPerCondition, valid(ind) = false; end
end

X = squeeze(data(electrodePair(1),:,valid)).';  % trial x time
Y = squeeze(data(electrodePair(2),:,valid)).';  % trial x time
Q = surpriseAll(valid);
C = conditionAll(valid);

% Remove trials with missing values in either selected electrode.
validXY = all(isfinite(X),2) & all(isfinite(Y),2);
X = X(validXY,:); Y = Y(validXY,:); Q = Q(validXY); C = C(validXY);

[result.CoCI,result.CMI1,result.CMI2,result.jointCMI, ...
    result.nJointMIAttempted,result.nJointMINaN] = ...
    compute_CoCI_timecourse_simple(X,Y,Q,C,minTrialsPerCondition);

result.jointMINaNProportion = result.nJointMINaN / ...
    max(result.nJointMIAttempted,1);

result.dataset = J.dataset;
result.flyNum = J.flyNum;
result.blockNum = J.blockNum;
result.electrodePair = electrodePair;
result.trialSelection = 'all';
result.conditioning = 'number_of_preceding_standards + physical_stimulus_colour';
result.nTrialsUsed = size(X,1);
result.nPerm = nPerm;
result.permAlpha = 0.05;
result.permutationCorrection = 'maximumStatistic';
result.correctionScope = 'timeTime';

% Optional simple null: shuffle surprise within each conditioning bin.
if nPerm > 0
    rng(100000*flyInd + 100*electrodePair(1) + electrodePair(2),'twister');
    result.CoCI_perm = nan(size(result.CoCI,1),size(result.CoCI,2),nPerm,'single');
    for p = 1:nPerm
        Qperm = Q;
        for c = unique(C).'
            ind = find(C == c);
            Qperm(ind) = Q(ind(randperm(numel(ind))));
        end
        result.CoCI_perm(:,:,p) = single(compute_CoCI_timecourse_simple( ...
            X,Y,Qperm,C,minTrialsPerCondition));
    end
    result.permutationStats = coci_max_statistic_test( ...
        result.CoCI,result.CoCI_perm,result.permAlpha);
    result.pValues = result.permutationStats.pValuesFWER;
    result.sigMask = result.permutationStats.sigMaskFWER;
else
    result.CoCI_perm = [];
    result.pValues = [];
    result.sigMask = [];
    result.permutationStats = [];
end

save(fullfile(outputDir, sprintf('CoCI_%s_%s_%s_E%d_E%d.mat', ...
    string(J.dataset),string(J.flyNum),string(J.blockNum), ...
    electrodePair(1),electrodePair(2))), 'result', '-v7.3');
end

function [coCI,cmi1,cmi2,jointCMI,nJointMIAttempted,nJointMINaN] = ...
    compute_CoCI_timecourse_simple(X,Y,Q,C,minTrials)
% Weighted within-condition calculation using gcmi_model_cd.
[~,~,qCode] = unique(Q); qCode = qCode - 1;
[~,~,cCode] = unique(C); cCode = cCode - 1;
conditions = unique(cCode);
n = size(X,1);
cmi1 = nan(1,size(X,2)); cmi2 = nan(1,size(Y,2));
jointCMI = nan(size(X,2),size(Y,2));
nJointMIAttempted = 0;
nJointMINaN = 0;

for t = 1:size(X,2)
    for c = conditions.'
        ind = cCode == c & isfinite(X(:,t));
        if sum(ind) < minTrials, continue; end
        [x,q] = usableInputs(X(ind,t),qCode(ind),minTrials);
        if ~isempty(x), cmi1(t) = addWeighted(cmi1(t),gcmi_model_cd(x,q,max(q)+1),sum(ind)/n); end
    end
end
for u = 1:size(Y,2)
    for c = conditions.'
        ind = cCode == c & isfinite(Y(:,u));
        if sum(ind) < minTrials, continue; end
        [y,q] = usableInputs(Y(ind,u),qCode(ind),minTrials);
        if ~isempty(y), cmi2(u) = addWeighted(cmi2(u),gcmi_model_cd(y,q,max(q)+1),sum(ind)/n); end
    end
end
for t = 1:size(X,2)
    for u = 1:size(Y,2)
        value = 0;
        jointHasNaN = false;
        for c = conditions.'
            ind = cCode == c & isfinite(X(:,t)) & isfinite(Y(:,u));
            if sum(ind) < minTrials, continue; end
            % The joint estimator has two continuous dimensions.  Each
            % surprise class therefore needs at least three observations and
            % the joint response must have rank two.
            [xy,q] = usableInputs([X(ind,t),Y(ind,u)],qCode(ind),minTrials,3);
            if isempty(xy), continue; end

            nJointMIAttempted = nJointMIAttempted + 1;
            try
                jointValue = gcmi_model_cd(xy,q,max(q)+1);
            catch
                % Singular/non-positive-definite covariance: retain NaN and continue.
                jointValue = NaN;
            end

            if isnan(jointValue)
                nJointMINaN = nJointMINaN + 1;
            else
                value = value + sum(ind)/n * jointValue;
            end
        end
        if jointHasNaN
            jointCMI(t,u) = NaN;
        else
            jointCMI(t,u) = value;
        end
    end
end
coCI = cmi1(:) + cmi2 - jointCMI;
end

function value = addWeighted(old,new,w)
if isnan(old), value = w*new; else, value = old+w*new; end
end

function [x,q] = usableInputs(x,q,minTrials,minPerLevel)
if nargin < 4, minPerLevel = 2; end
keep = isfinite(q);
for level = unique(q(keep)).'
    levelInd = keep & q == level;
    if sum(levelInd) < minPerLevel, keep(levelInd) = false; end
end
x = x(keep,:); q = q(keep);
if size(x,1) < minTrials || numel(unique(q)) < 2 || ...
        any(std(x,0,1) == 0) || (size(x,2) > 1 && rank(x) < size(x,2))
    x = []; q = [];
else
    [~,~,q] = unique(q); q = q - 1;
end
end
