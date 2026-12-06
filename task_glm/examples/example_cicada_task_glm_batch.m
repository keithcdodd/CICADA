%% Example: run separate first-level CICADA task GLMs over several scans
% Each scan gets its own output. This is not a second-level/group GLM.
% Requires completed CICADA outputs and enough RAM for each 4-D BOLD individually.

cicadaRepo = '/path/to/CICADA';
addpath(fullfile(cicadaRepo,'task_glm'),'-begin');

cicadaDir = '/path/to/bids_data/derivatives/cicada';
resultRoot = '/path/to/separate/task_glm_results';

% One row per scan: select Auto or Manual IC classification independently.
scans = {
    'sub-001', 'ses-01', 'nback_run-01', 'auto';
    'sub-002', 'ses-01', 'nback_run-01', 'auto';
    'sub-003', 'ses-01', 'nback_run-01', 'auto'  % change to 'manual' only if completed
};

% Prespecify shared design choices; names must exist in each scan's
% hrf_conditions_raw.csv, and each scan must have matching task timing.
contrasts = struct('name','TwoBack_minus_ZeroBack', ...
    'conditions',{{'two_back','zero_back'}},'weights',[1,-1]); % two_back - zero_back

% Inspect the dry-run status for each scan before enabling full fitting.
doFullFitAndExport = false;
% Optional: one completed, verified Group preparation for this batch.
% Leave empty to fit the original BOLD and ICA noise regressors together.
% Otherwise use a separate batch for each Group
% preparation. Do not use the QC update after Manual changes as an image source.
groupOutputDir = ''; % e.g. '/path/to/completed/group/output'


for k = 1:size(scans,1)
    cfg = struct();
    cfg.scanDir = fullfile(cicadaDir,scans{k,1},scans{k,2},scans{k,3});
    cfg.inputMode = 'original_joint';
    cfg.icSelection = scans{k,4};
    cfg.namedContrasts = contrasts;
    cfg.driftModel = 'cosine';
    cfg.highPassHz = 0.008;
    if ~isempty(groupOutputDir)
        cfg.inputMode = 'group_matched';
        cfg.driftModel = 'polynomial';
        cfg = rmfield(cfg,'highPassHz'); % use the temporal settings saved by Group CICADA
        recipeName = sprintf('%s_%s_task-%s_matched_recipe.json', ...
            scans{k,1},scans{k,2},scans{k,3});
        cfg.groupRecipe = fullfile(groupOutputDir,'preparation_recipes',recipeName);
        cfg.allowGroupExport = doFullFitAndExport; % provisional variance only
    end
    cfg.model = 'AR1';
    cfg.resultRoot = resultRoot;
    cfg.dryRun = ~doFullFitAndExport; % default: no fitting or writes

    R = cicada_task_glm(cfg); %#ok<NASGU>
    fprintf('Scan %d/%d: %s (%s)\n',k,size(scans,1),scans{k,1},R.status);
end

% The output maps are individual-scan first-level effects.
% No across-subject fixed/mixed-effects model is performed by this loop.

% See the Group-matched single-scan example for its input requirements.
% Contrast estimates and provisional variance estimates only; no calibrated
% significance maps.
