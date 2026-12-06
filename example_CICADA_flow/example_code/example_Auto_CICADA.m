%% Automatic CICADA: edit paths and start with a small set of scans
% After Auto, use example_Group_CICADA.m for Group QC. For selective IC
% review use example_Group_CICADA_Review.m; reviewing every scan manually
% is optional. Use the fMRIPrep example to locate inputs automatically, or the direct
% Auto example to specify individual image paths in the loop below.

CICADA_script_path = '/path/to/CICADA';
addpath(genpath(CICADA_script_path))
base_dir = '/path/to/project';
template_space = 'MNI152NLin6Asym';
res = '2'; % depending on your BIDS naming for res

redo_mel = 0; % reuse compatible ICA results (MELODIC); 1 = rerun ICA
mel_fol = [];


cicada_dir = [base_dir, '/bids_data/derivatives/cicada'];
sub_ids = {'001', '002', '003'};

% QC comparison: 8p = 6 motion parameters + CSF + white matter.
% Other supported options include 6p, 12p, 16p, 18p, 24p, 28p, 30p,
% 32p and 36p. Or give a comparison image path for each subject.
compare_files = {'8p'};

% For task fMRI, provide the events TSV used to describe the task timing.
% One shared file is fine if timing is identical; otherwise give one per scan.
task_events_files = {}; % rest
% task_events_files = {'/path/to/shared_nback_events.tsv'}; % identical timing
% Or supply one events TSV per subject, in sub_ids order.

ses_id = '01';
task_name = 'rest'; % e.g. 'nback_run-01' for a task with a run number
fmriprep_dir = [base_dir, '/bids_data/derivatives/fmriprep'];

% Set despike to 1 to conservatively despike the fMRI data before ICA.
% CICADA uses sparse, GM-only AFNI-inspired localedit despiking to reduce
% extreme voxel-time outliers that may interfere with ICA decomposition.
% The tested CICADA default uses cut2 = 6. Despiking remains optional and
% was not used as part of the original CICADA publication.
despike = 0;
task_timing_options = struct(); % leave empty to use timing from the fMRI derivative metadata which is recommended

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% usually do not need to edit anything below here

if isempty(compare_files)
    compare_files = {'8p'}; % if just doing default or forgot to set the parameter
end

if isempty(task_events_files)
    task_events_files = []; % no task event files being used
end

if length(compare_files) ~= length(sub_ids)
    if length(compare_files) ~= 1
        % assuming you are running one session and one task at a time here
        fprintf('Compare Files must either be the same length as the subjects you are looking at, or length of 1\n')
        return;
    end
end

if length(task_events_files) ~= length(sub_ids)
    if length(task_events_files) ~= 1 && ~isempty(task_events_files)
        % assuming you are running one session and one task at a time here
        fprintf('Task event files must either be the same length as the subjects you are looking at, or length of 1, or length of 0\n')
        return;
    end
end

% loop through the subjects
for i = 1:length(sub_ids)
    % grab current sub id
    sub_id = sub_ids{i};
    output_dir = [cicada_dir, '/sub-', sub_id, '/ses-', ses_id, '/', task_name];

    % comparison(s)
    if length(compare_files) > 1
        compare_file = compare_files{i};
    elseif isempty(compare_files)
        compare_file = '8p';
    else
        compare_file = compare_files{1};
    end

    % task event(s)
    if length(task_events_files) > 1
        task_events_file = task_events_files{i};
    elseif isempty(task_events_files)
        task_events_file = [];
    else
        task_events_file = task_events_files{1};
    end

    % default melodic folder location
    mel_fol = [cicada_dir, '/sub-', sub_id, '/ses-', ses_id, '/', task_name, '/melodic'];
    
    % grab functionals
    func_dir = [fmriprep_dir, '/sub-', sub_id, '/ses-', ses_id, '/func'];
    funcfile = [func_dir, '/sub-', sub_id, '_ses-', ses_id, '_task-', task_name, '_space-', template_space, '_res-', res, '_desc-preproc_bold.nii.gz'];
    funcmask = [func_dir, '/sub-', sub_id, '_ses-', ses_id, '_task-', task_name, '_space-', template_space, '_res-', res, '_desc-brain_mask.nii.gz'];
    confoundsfile = [func_dir, '/sub-', sub_id, '_ses-', ses_id, '_task-', task_name, '_desc-confounds_timeseries.tsv'];
    
    % grab anatomicals
    anat_dir = [fmriprep_dir, '/sub-', sub_id, '/ses-', ses_id, '/anat'];
    anatfile = [anat_dir, '/sub-', sub_id, '_ses-', ses_id, '_space-', template_space, '_res-', res, '_desc-preproc_T1w.nii.gz'];
    anatmask = [anat_dir, '/sub-', sub_id, '_ses-', ses_id, '_space-', template_space, '_res-', res, '_desc-brain_mask.nii.gz'];
    gm_prob = [anat_dir, '/sub-', sub_id, '_ses-', ses_id, '_space-', template_space, '_res-', res, '_label-GM_probseg.nii.gz'];
    wm_prob = [anat_dir, '/sub-', sub_id, '_ses-', ses_id, '_space-', template_space, '_res-', res, '_label-WM_probseg.nii.gz'];
    csf_prob = [anat_dir, '/sub-', sub_id, '_ses-', ses_id, '_space-', template_space, '_res-', res, '_label-CSF_probseg.nii.gz'];

    % default tolerance
    tolerance = 5;

    Auto_CICADA(output_dir, funcfile, funcmask, confoundsfile, redo_mel, mel_fol, compare_file, task_events_file, anatfile, anatmask, gm_prob, wm_prob, csf_prob, tolerance, despike, task_timing_options)
end
