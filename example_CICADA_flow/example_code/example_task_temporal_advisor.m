%% Optional: assess detrending and filtering outside Group CICADA
% Most CICADA users can set temporal_advisor='assess' in the Group example.
% Use this script if you want to study filtering before running CICADA, or
% assess several groups together. Requires MATLAB Signal Processing Toolbox;
% no FSL or ICA is needed for the assessment. The report estimates how
% settings affect a task model; it does not filter the fMRI images.

%% Standalone fMRIPrep example
cicadaRepo = '/path/to/CICADA';
addpath(fullfile(cicadaRepo,'helper_functions'), ...
    fullfile(cicadaRepo,'task_glm','helper_functions'));
boldFile='/path/to/sub-001_task-nback_run-01_space-MNI_desc-preproc_bold.nii.gz';
jsonFile='/path/to/sub-001_task-nback_run-01_space-MNI_desc-preproc_bold.json';
eventsFile='/path/to/sub-001_task-nback_run-01_events.tsv';
info=niftiinfo(boldFile); % header inspection; compressed files may incur I/O
meta=jsondecode(fileread(jsonFile));
assert(numel(info.ImageSize)==4);
a=struct('Key',"sub-001/ses-01/nback_run-01",'TR',double(meta.RepetitionTime), ...
    'N',double(info.ImageSize(4)),'EventsFile',eventsFile,'PreprocBoldJSON',jsonFile);
% If the derivative metadata cannot establish sampling time, supply an
% independently checked scalar phase or vector of times explicitly:
% a.SampleTimesSeconds = verifiedPhaseSeconds;
% Supported simple events: onset, duration, trial_type. Extra model columns
% require an explicit raw design a.X (canonical-only diagnostics).
cfg=struct('Acquisitions',a,'OutputDir','/path/to/project/temporal_assessments/nback_v1');
R=cicada_task_temporal_advisor(cfg);
disp(R.Status); disp(R.Profiles);
% Add multiple elements to cfg.Acquisitions for a shared cohort assessment.

%% Optional: choose common settings across several groups
% Use this alternative section if you want one report across several
% sessions or runs. Uncomment the example and edit it for your data.
% Otherwise, compare the individual Group reports and choose common settings.
% Include only scans that exist and that you intend to process.
% addpath(genpath(cicadaRepo));
% cicadaDir = '/path/to/project/bids_data/derivatives/cicada';
% groupRoot = '/path/to/project/bids_data/derivatives/cicada_group_qc';
% T1 = cicada_task_filter_group_roster(cicadaDir,'nback_run-01', ...
%     {'001','002'},{'01','01'},{'0','0'},repmat({'/path/to/run01_events.tsv'},1,2));
% T2 = cicada_task_filter_group_roster(cicadaDir,'nback_run-02', ...
%     {'001','003'},{'01','01'},{'0','0'},repmat({'/path/to/run02_events.tsv'},1,2));
% newFolder = fullfile(groupRoot,'temporal_assessments','nback_joint_v1');
% R = cicada_task_temporal_advisor(struct('Roster',[T1;T2],'OutputDir',newFolder));
% disp(R.Profiles);
% In example_Group_CICADA.m, set temporal_assessment_file to
% fullfile(newFolder,'assessment.json') and use the same chosen settings
% for each intended Group run. Each run verifies its own acquisition subset.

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
% Save temporalInfo to document the processing settings. No smoothing here.
% Sequential filtering after ICA is NOT matched temporal/ICA cleanup.
% Match task design, nuisance regressors and covariance to actual operations.
