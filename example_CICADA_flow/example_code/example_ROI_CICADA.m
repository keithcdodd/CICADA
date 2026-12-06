%% Extract mean BOLD time series from regions of interest (ROIs)
% Can be useful for resting-state or task-based connectivity analysis
% Run after an fMRI scan is already processed. ROI extraction is a
% SEPARATE descriptive utility; it does not run ICA, task GLM or Group QC.
% Input BOLD may be subject-level CICADA cleaned or a suitable unsmoothed
% Group-prepared scan. For small anatomical ROIs, prefer non-smoothed data.
% Atlas geometry must already match BOLD: There is no implicit resampling.
%
% 1. EDIT PATHS. ROI files may be in any atlas.
cicadaRepo = '/path/to/CICADA';
cicadaDir = '/path/to/project/bids_data/derivatives/cicada';
subject = '001'; session = '01'; task = 'rest';
scanDir = fullfile(cicadaDir,['sub-' subject],['ses-' session],task);
boldFile = fullfile(scanDir,'cleaned',sprintf( ...
    'sub-%s_ses-%s_task-%s_CICADA_auto_nonagg_bold.nii.gz',subject,session,task));
% Edit boldFile to the exact Manual or unsmoothed Group NIfTI if needed.

% Choose your ROI file. A labeled atlas has one positive integer per region.
roiFiles = {'/path/to/labeled_atlas.nii.gz'};
roiTypes = {'labels'};
% For a binary mask use 'binary', or for a weighted map use 'weighted'.
% You may also supply multiple files, with one type per file. A 4-D mask
% or weight file defines one ROI per volume.

resultDir = '/path/to/NEW_ROI_RESULTS_DIRECTORY';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% usually do not need to edit anything below here

% Add only the public entry folder; helpers are added/restored internally.
addpath(fullfile(cicadaRepo, 'roi'), '-begin');

% 2. Use the scan's analysis-quality mask to exclude unreliable voxels.
% This is DISTINCT from CICADA's broad funcmask.nii.gz used for ICA.
cfg = struct();
cfg.boldFile = boldFile;
cfg.roiFiles = roiFiles;
cfg.roiTypes = roiTypes;
cfg.scanDir = scanDir;     % resolves funcmask_constrained.nii.gz
% Alternatively: cfg.qualityMaskFile = '/path/to/ALIGNED_MASK.nii.gz';
% Omit a quality mask ONLY deliberately: cfg.allowNoQualityMask = true;
cfg.minCoverageFraction = 0; % user-defined, no validated universal cutoff
cfg.minValidVoxels = 1;

% 3. Check that the ROI images align and inspect usable voxel coverage.
cfg.dryRun = true;
P = cicada_roi_timeseries(cfg);
disp(P.coverage);

% 4. Deliberately opt in to writing three new files (no overwriting):
% roi_mean_timeseries.csv, roi_coverage.csv, roi_provenance.json.
% The CSV columns roi_001 etc. map to atlas labels in roi_coverage.csv.
% A dry run does not read all BOLD time points; full extraction does.
doExtractAndExport = false;
if doExtractAndExport
    cfg.dryRun = false;
    cfg.writeOutputs = true;
    cfg.outputDir = resultDir;  % parent must exist; directory must NOT exist
    R = cicada_roi_timeseries(cfg);
    fprintf('ROI extraction: %s\n', R.status);
    disp(R.coverage);
end

% This extracts mean BOLD time series, not task contrast maps or statistical
% significance. Check the coverage results before analyzing the time series.

% Compute correlations or task-adjusted connectivity separately; choose
% whether to retain task responses based on the scientific question.
