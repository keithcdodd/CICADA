%% CICADA task temporal advisor: standalone or existing CICADA acquisitions
% Run from MATLAB with CICADA helper_functions and task_glm/helper_functions
% on the path. Signal Processing Toolbox required. No FSL or ICA needed.
% Assessment is conditional on model and timing, not a processing command.
% Edit paths and supply the verified event-clock sampling reference.

%% Standalone fMRIPrep example
boldFile='/path/to/sub-01_task-example_run-01_space-MNI_desc-preproc_bold.nii.gz';
jsonFile='/path/to/sub-01_task-example_run-01_space-MNI_desc-preproc_bold.json';
eventsFile='/path/to/sub-01_task-example_run-01_events.tsv';
info=niftiinfo(boldFile); % header inspection; compressed files may incur I/O
meta=jsondecode(fileread(jsonFile));
assert(numel(info.ImageSize)==4);
a=struct('Key',"sub-01/example/run-01",'TR',double(meta.RepetitionTime), ...
    'N',double(info.ImageSize(4)),'EventsFile',eventsFile,'PreprocBoldJSON',jsonFile);
% If the derivative metadata cannot establish sampling time, supply an
% independently checked scalar phase or vector of times explicitly:
% a.SampleTimesSeconds = verifiedPhaseSeconds;
% Supported simple events: onset, duration, trial_type. Extra model columns
% require an explicit raw design a.X (canonical-only diagnostics).
cfg=struct('Acquisitions',a,'OutputDir',fullfile(pwd,'example_temporal_assessment'));
R=cicada_task_temporal_advisor(cfg);
disp(R.Status); disp(R.Profiles);
% Add multiple elements to cfg.Acquisitions for a shared cohort assessment.

%% Existing CICADA inputs: use the identical engine (no Auto rerun)
% T = table(ScanKey,ScanDir,EventsFile,Selected);
% R = cicada_task_temporal_advisor(struct('Roster',T,'OutputDir',newFolder));

%% Optional explicit application of chosen temporal settings (not automatic)
% Prefer matched Group CICADA for CICADA ICA-denoised activation analysis.
% For an independent sequential temporal processing branch, validate the
% mask and BOLD geometry/affine, TR in seconds, previous operations, and
% output folder. Do not use a previously filtered file without accounting
% for the combined operation. Existing CICADA helper restores voxel means.
% Example (after reviewing the report):
% degree=3; fpass=[0 .18]; % illustrative only; not a universal default
% maskFile='/path/to/aligned_mask.nii.gz';
% outDir='/path/to/new_temporal_output';
% assert(~isfolder(outDir)&&~isfile(outDir)); mkdir(outDir);
% [filteredFile,temporalInfo]=detrend_filter_smooth(boldFile,maskFile,outDir,0,fpass,degree);
% Save temporalInfo with analysis provenance. No smoothing in this call.
% Sequential filtering after ICA is NOT matched temporal/ICA cleanup.
% Match task design, nuisance regressors and covariance to actual operations.
