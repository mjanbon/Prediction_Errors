%% INSPECT COLOUR COUNTS IN JITTER-ERP DATA
% Reports standard/deviant counts for each physical stimulus colour.

clear; clc

file = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
    'Data', 'Drosophila_LFP', ...
    'Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat');
S = load(file, 'jitterERP');

for k = 1:numel(S.jitterERP)
    J = S.jitterERP(k);
    type = J.trialMeta(:,4);                 % 0 = standard, 1 = deviant
    colour = string(J.physicalStimulus(:));

    [g, typeName, colourName] = findgroups(type, colour);
    n = splitapply(@numel, type, g);

    fprintf('\nEntry %d: dataset=%s, fly=%s, block=%s\n', k, ...
        string(J.dataset), string(J.flyNum), string(J.blockNum));
    disp(table(typeName, colourName, n, ...
        'VariableNames', {'trialType', 'colour', 'count'}));
end
