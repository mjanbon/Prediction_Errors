function main_CoCI_jitterERP_task(task_id, USING_HPC, nPerm)
%% SLURM ARRAY ENTRY POINT FOR CoCI JITTER-ERP ANALYSIS
% One task = one jitterERP entry x one ordered electrode pair.

if nargin < 2 || isempty(USING_HPC), USING_HPC = 2; end
if nargin < 3 || isempty(nPerm), nPerm = 0; end

if USING_HPC == 2
    jitterERPFile = '/data/SBBS-PIDProject/Maxime/Drosophila_Data/Drosophila_LFP/Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat';
    outputDir = '/data/SBBS-PIDProject/Maxime/Drosophila_Data/Drosophila_LFP/CoCI_Data';
elseif USING_HPC == 1
    jitterERPFile = '/home/mj649/rds/hpc-work/Drosophila_Data/Drosophila_LFP/Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat';
    outputDir = '/home/mj649/rds/hpc-work/Drosophila_Data/Drosophila_LFP/CoCI_Data';
else
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    jitterERPFile = fullfile(root,'CoI-pipeline','Data','Drosophila_LFP', ...
        'Rdaytime_jitteringExperiment_jitteringExperiment_jitterERP.mat');
    outputDir = fullfile(root,'CoI-pipeline','Data','Drosophila_LFP','CoCI_Data');
end

S = load(jitterERPFile,'jitterERP');
nEntries = numel(S.jitterERP);
nChannelsPerEntry = arrayfun(@(x) size(x.Datas,1), S.jitterERP);
nChannels = 15;  % Analyse only E1-E15, matching the original CoI analysis.
if any(nChannelsPerEntry < nChannels)
    error('Every jitterERP entry must contain at least 15 channels. Found: %s', ...
        mat2str(nChannelsPerEntry));
end
nTasks = nEntries * nChannels * nChannels;

if task_id < 1 || task_id > nTasks
    fprintf('Task %d is outside the valid range 1-%d. Exiting.\n',task_id,nTasks);
    return
end

% MATLAB column-major mapping: electrode 1 changes fastest.
zeroBased = task_id - 1;
pairIndex = mod(zeroBased,nChannels*nChannels);
flyInd = floor(zeroBased/(nChannels*nChannels)) + 1;
electrode1 = mod(pairIndex,nChannels) + 1;
electrode2 = floor(pairIndex/nChannels) + 1;

fprintf('Task %d/%d: entry %d, electrodes E%d-E%d\n', ...
    task_id,nTasks,flyInd,electrode1,electrode2);

main_CoCI_jitterERP(jitterERPFile,outputDir,flyInd, ...
    [electrode1 electrode2],nPerm,USING_HPC);
end
