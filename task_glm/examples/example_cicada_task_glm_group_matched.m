%% Example: experimental task GLM after verified matched Group CICADA
% This analyzes ONE previously completed task-fMRI scan. It does NOT run
% Auto/Manual/Group CICADA, MELODIC, or second-level inference.
%
% REQUIREMENTS FOR THIS SPECIFIC MODE:
%   - The Group run used temporal_cleanup_mode = 'matched'.
%   - Its preparation used an explicitly recorded polynomial degree 0-5,
%     smoothing_kernel = 0 mm and voxelwise_scale_flag = 0.
%   - The analysis accounts for the Group temporal processing in the model.
%   - The *_matched_recipe.json file saved by Group CICADA is present and valid.
%   - The source scan has hrf_conditions_raw.csv and verified task timing.
% Older Group images without the required processing record are not supported.
% Contrast estimates (COPE) and variance estimates (VARCOPE) are experimental;
% no calibrated t, z, p or second-level inference is produced here.
%
% 1. EDIT THESE PATHS / RUN IDENTIFIERS FOR YOUR DATA.
cicadaRepo = '/path/to/CICADA';
bidsRoot = '/path/to/bids_data';
subject = '001';
session = '01';
runFolder = 'nback_run-01';   % must match the completed CICADA run folder
icSelection = 'auto';          % 'manual' only for a completed Manual run

groupOutputDir = fullfile(bidsRoot, 'derivatives', 'cicada_group_qc', ...
    runFolder, 'CICADA_auto_ses_01'); % edit to the ACTUAL Group output dir
resultRoot = '/path/to/NEW_INDEPENDENT_TASK_GLM_RESULTS';

% One-time code entry point. No recursive addpath/genpath needed.
addpath(fullfile(cicadaRepo, 'task_glm'), '-begin');

% 2. Locate the processing record saved by this Group run.
% Each scan has its own JSON file. Use the one for this scan and run.
cicadaDir = fullfile(bidsRoot,'derivatives','cicada'); % edit if named differently
scanDir = fullfile(cicadaDir, ...
    ['sub-' subject], ['ses-' session], runFolder);
recipeName = sprintf('sub-%s_ses-%s_task-%s_matched_recipe.json', ...
    subject, session, runFolder);
recipeFile = fullfile(groupOutputDir, 'preparation_recipes', recipeName);

assert(isfolder(scanDir), 'Missing completed scan: %s', scanDir);
assert(isfile(recipeFile), ...
    ['Missing Group processing record: %s. Do not substitute ', ...
     'an older Group image or a manually created JSON file.'], recipeFile);

% 3. Define contrast and covariance model BEFORE inspecting results.
% Condition names MUST exactly match the scan's hrf_conditions_raw.csv.
% These n-back condition labels are illustrative; use your actual labels.
cfg = struct();
cfg.scanDir = scanDir;
cfg.icSelection = icSelection;
cfg.inputMode = 'group_matched';
cfg.groupRecipe = recipeFile;
cfg.namedContrasts = struct('name', 'TwoBack_minus_ZeroBack', ...
    'conditions', {{'two_back', 'zero_back'}}, 'weights', [1, -1]);
cfg.driftModel = 'polynomial';
% Omit driftDegree to use the detrending degree saved by Group CICADA. An explicitly
% supplied degree must match that value.
cfg.model = 'AR1';             % or 'AR2'; no automatic model selection
cfg.resultRoot = resultRoot;  % NEW analysis location, outside CICADA

% Optional: fit only scan-specific verified usable voxels, not entire
% broad ICA processing mask. The file must be in the SAME spatial grid.
% In older scans, check the analysis-quality mask and retained voxel coverage.
cfg.analysisMaskFile = fullfile(scanDir, 'funcmask_constrained.nii.gz');

% 4. First check the input images, processing history, task model and mask.
% This is a true dry run: no BOLD fitting, no files written.
cfg.dryRun = true;
P = cicada_task_glm(cfg);
fprintf('Group task GLM input check: %s\n', P.status);

% 5. After preflight, deliberately opt in to a FULL first-level export.
% WARNING: this reads the full 4-D image; confirm sufficient RAM.
% It will refuse an existing output directory and will never produce
% calibrated significance maps. Set true ONLY when ready to fit/export.
doFullFitAndExport = false;
if doFullFitAndExport
    cfg.dryRun = false;
    cfg.runAnalysis = true;
    cfg.writeOutputs = true;
    cfg.allowGroupExport = true;
    cfg.maxVoxels = Inf;
    cfg.allowAllVoxels = true;
    cfg.allowLargeRun = true;
    R = cicada_task_glm(cfg);
    fprintf('Group first-level export: %s\n', R.status);
end
