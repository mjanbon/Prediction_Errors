%% INSPECT CMI CONDITION AND SURPRISE COUNTS
% Reports trial counts and surprise-level counts within each
% repetition-history + colour condition.

clear; clc

file = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
    'Data', 'Drosophila_LFP', ...
    'Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat');
S = load(file, 'jitterERP');

for k = 1:numel(S.jitterERP)
    J = S.jitterERP(k);
    surprise = J.recentStimWindowSurpriseBits(:, ...
        find(J.recentStimWindowTrials == 10, 1));
    history = J.trialMeta(:,5);
    colour = string(J.physicalStimulus(:));
    valid = ~isnan(surprise) & ~isnan(history) & colour ~= "";
    condition = string(history) + "_" + colour;

    fprintf('\nEntry %d: %s fly %s block %s\n', k, ...
        string(J.dataset), string(J.flyNum), string(J.blockNum));

    for c = unique(condition(valid)).'
        ind = valid & condition == c;
        levels = unique(surprise(ind));
        counts = arrayfun(@(q) sum(ind & surprise == q), levels);

        fprintf('  Condition %s: n = %d, surprise levels = %d\n', ...
            c, sum(ind), numel(levels));
        disp(table(levels(:), counts(:), ...
            'VariableNames', {'surpriseLevel','count'}));
    end
end
