%% Group CICADA: prepare cleaned images and review quality across scans
% Run after Automatic or Manual CICADA. Start with the settings below.
% Group CICADA prepares the images and saves quality-control (QC) results.
% You can optionally run group independent component analysis (Group ICA).
% For task fMRI, the optional advisor helps choose detrending and filtering
% settings that balance noise suppression and preservation of the task model.
% After processing, inspect the QC results. Use example_Group_CICADA_Review.m
% if you want to inspect ICs and make manual changes to selected scans.

%% Paths and scans: edit for your own dataset

CICADA_script_path = '/path/to/CICADA';
addpath(genpath(CICADA_script_path))
base_dir = '/path/to/project';
cicada_dir = [base_dir, '/bids_data/derivatives/cicada'];
group_qc_home = [base_dir, '/bids_data/derivatives/cicada_group_qc']; % general output directory
task_name = 'rest'; % e.g. 'nback_run-01'
output_dirname = 'CICADA_auto_ses_01'; % unique name for the outputs specific to this group
sub_ids = {'001', '002', '003'}; % subject IDs without sub-
ses_id = {'01'}; % one session for this group, without ses-
exclude = {''}; % subjects to leave out entirely, e.g. incomplete scans
adjusted = {''}; % subjects with completed Manual CICADA to use instead of Auto
task_event_file = {''}; % rest; or {'/path/to/shared_nback_events.tsv'}
% If event timing differs across scans, give one events TSV per subject,
% in the same order as sub_ids.

%% Image processing settings
file_tag = '_auto_'; % use '_manual_' for a group of Manual CICADA scans
voxelwise_scale_flag = 0; % 1 = scale each voxel time series after temporal processing and smoothing
smoothing_kernel = 0; % Gaussian FWHM in mm; 0 = none, -1 = 1.5 x mean voxel size
% Set smoothing based on the analysis; keep 0 for the matched task GLM.

compare_tag = '8p'; % comparison image: 6 motion parameters + CSF + white matter
% Choose a comparison tag used in your Auto/Manual CICADA outputs.

fpass = []; % Hz; no additional temporal filter
% Examples only: [0 0.15] low-pass, [0.008 0.15] bandpass.
% High-pass: [low high], with finite high >= Nyquist (1/(2*TR)).
detrended_degree = 2; % remove quadratic trends; choose based on your analysis
% Group ICA is optional. Both choices prepare images and calculate QC.
run_group_ica = false; % true = also run Group ICA

%% Optional clinical metadata
% Supply a ready-to-use CSV/XLSX or MATLAB table: one row per subject,
% a column named subject (text IDs matching sub_ids, no sub- prefix),
% and any desired covariates, e.g. age, sex. Select the relevant session
% and columns yourself before supplying it. Avoid existing QC column names.
% Missing measurements are fine; each requested subject needs a unique row.
subject_level_data_table = table(); % no metadata by default
metadata_file = ''; % e.g. '/path/to/session01_metadata.csv'
metadata_sheet = ''; % optional Excel sheet
% Or supply a table directly, leaving metadata_file empty:
% subject_level_data_table = table({'001';'002';'003'},[40;20;33], ...
%     {'Female';'Male';'Female'},'VariableNames',{'subject','age','sex'});

%% Optional: help choosing detrending and filtering for task fMRI
% Most users only need to choose one of these three options:
%   'manual'    : use the detrended_degree and fpass settings above.
%   'assess'    : see how different settings affect the task model and
%                 estimated noise suppression, without processing images.
%                 Review profiles.csv and assessment.png, set your chosen
%                 degree and frequency range above, then run with 'manual'.
%   'automatic' : use the advisor's suggested settings and process images.
%                 If no suggestion is available, choose settings yourself.
% The advisor uses task timing and a model of the signal and noise. It does
% not measure actual neural signal recovery or guarantee optimal settings.
% For resting-state data use 'manual'. For multiple groups, compare their
% reports and choose the same settings when appropriate for your study.
temporal_advisor = 'manual'; % 'manual', 'assess', 'automatic'
% Reports are saved beside the planned Group output (folder name ends in
% _task_temporal_assessment). Use a new output_dirname for a new assessment.
% Optional: specify a previously saved assessment.json, including a joint
% assessment (see example_task_temporal_advisor.m). If empty, use the report
% beside this Group output when available.
temporal_assessment_file = '';
temporal_rationale = ''; % optional note explaining your choice of settings

%% Advanced settings: usually leave unchanged
% Matched processing detrends/filters the original BOLD and ICA time courses
% consistently before removing noise ICs. Use legacy_sequential only to
% reproduce older processing. For the experimental Group task GLM use
% matched, degree 0-5, no smoothing and no voxelwise scaling.
temporal_cleanup_mode = 'matched';
bids_root = ''; % optional: BIDS dataset root for additional metadata
redo_melodic = 0; % 1 = request a new Group ICA decomposition
% To recover from an interrupted run, stop the old process, keep its folder
% and set preparation_cache_source to that folder. Use a NEW output_dirname
% and the same scans and settings. CICADA checks which completed work can
% be reused and recalculates group-level QC. Do not move/delete the old folder.
write_qc_checkpoints = true; % save per-scan progress for possible recovery
preparation_cache_source = ''; % empty for first run
reference_cache_dir = ''; % optional saved original/comparison images (extra disk space)
qc_sampling_reference_count = []; % leave empty for default QC sampling
allow_relocated_scan_qc_cache = false; % leave unchanged unless reusing relocated QC files


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Normally no edits are needed below this point.

% Arrange the inputs for CICADA.
% Generate ses_ids
ses_ids = repmat(ses_id, size(sub_ids));

% Generate task event file list (shared or one per requested scan)
if isempty(task_event_file) || (numel(task_event_file)==1 && isempty(task_event_file{1}))
    task_event_files = {};
elseif numel(task_event_file)==1
    task_event_files = repmat(task_event_file,size(sub_ids));
else
    assert(numel(task_event_file)==numel(sub_ids),'Supply one event path per scan.');
    task_event_files = reshape(task_event_file,size(sub_ids));
end

% Initialize other output lists
excludes = cell(size(sub_ids));
adjusteds = cell(size(sub_ids));

% Fill in 0 or 1
for i = 1:length(sub_ids)
    excludes{i}  = num2str(double(ismember(sub_ids{i}, exclude)));
    adjusteds{i} = num2str(double(ismember(sub_ids{i}, adjusted)));
end


% For reference: input lists for three resting-state scans:
% ses_ids = {'01', '01', '01'}; % needs to be same length as sub_ids, since they will match up one for one
% excludes = {'0', '0', '0'}; % if '1', you are excluding data from the dataset entirely (do not put into group CICADA folder) due to some error (e.g., scanner stopped halfway, incomplete image), see cicada_group_qc.m for more detail
% adjusteds = {'0', '0', '0'}; % if '1', there are image(s) that you have performed Manual CICADA on (e.g., for some reason Auto CICADA was not very accurate for subject_01, so you performed manual ICA denoising through Manual CICADA and want to use that image instead.
% task_event_files = {}; % the paths to the task event files, if this was task based.


%% Choose temporal processing settings (no edits needed)
advisor_mode = string(temporal_advisor);
assert(isscalar(advisor_mode) && ismember(advisor_mode,["manual","assess","automatic"]), ...
    'Choose manual, assess or automatic.');
has_task_events = any(strlength(string(task_event_files))>0);
task_temporal_mode = 'off';
task_temporal_options = struct();
assessment_dir = fullfile(group_qc_home,task_name, ...
    [output_dirname '_task_temporal_assessment']);
assessment_file = fullfile(assessment_dir,'assessment.json');
if ~isempty(temporal_assessment_file)
    assert(isfile(temporal_assessment_file),'Saved temporal assessment not found.');
    assessment_file = temporal_assessment_file;
end

if advisor_mode ~= "manual"
    assert(has_task_events,'The task advisor requires task events. Use manual for rest.');
    if ~isfile(assessment_file)
        roster = cicada_task_filter_group_roster(cicada_dir,task_name, ...
            sub_ids,ses_ids,excludes,task_event_files);
        cicada_task_temporal_advisor(struct('Roster',roster,'OutputDir',assessment_dir));
    end
    fprintf('Task temporal assessment: %s\n',assessment_file);
    A = jsondecode(fileread(assessment_file));
    fprintf('Assessment status: %s | Suggested setting: %s\n',A.Status,A.SuggestedSetting);
    if advisor_mode == "assess", return; end
    assert(strcmp(A.Status,'conditional_suggestion'), ...
        'No settings were suggested. Review the report, choose your settings and switch to manual.');
end

% If a saved report is available, check that it matches the scans and
% record the chosen settings with the Group results.
if has_task_events && isfile(assessment_file)
    A = jsondecode(fileread(assessment_file));
    if strcmp(A.Status,'conditional_suggestion')
        roster = cicada_task_filter_group_roster(cicada_dir,task_name, ...
            sub_ids,ses_ids,excludes,task_event_files);
        D = cicada_task_filter_discover(roster(roster.Selected,:));
        assert(D.CanAssess,'Cannot verify the current task designs against the saved assessment.');
        nyquist = max(1./(2*[D.Acquisitions.TR]));
        C = A.CandidateSummary;
        suggested = find(strcmp({C.Setting},A.SuggestedSetting));
        assert(isscalar(suggested),'Invalid suggested setting in report.');
        if advisor_mode == "automatic"
            detrended_degree = C(suggested).Degree;
            fpass = candidate_fpass(C(suggested),nyquist);
        end
        % Record whether the selected settings agree with the suggestion,
        % another tested option, or a user-defined choice.
        matches = false(size(C));
        for k = 1:numel(C)
            matches(k) = C(k).AllValid && C(k).Degree == detrended_degree && ...
                same_filter(C(k),fpass,nyquist);
        end
        if advisor_mode == "automatic"
            assert(matches(suggested),'Could not apply the suggested settings. No Group processing performed.');
        end
        rationale = string(temporal_rationale);
        if strlength(strtrim(rationale)) == 0
            if advisor_mode == "automatic"
                rationale = "User opted into automatic use of the conditional suggestion.";
            else
                rationale = "User supplied explicit detrending and filter settings.";
            end
        end
        task_temporal_mode = 'assess';
        task_temporal_options = struct('SharedAssessment',assessment_file, ...
            'Decision','alternative','Setting','custom','Rationale',rationale);
        if matches(suggested)
            task_temporal_options.Decision = 'accepted';
            task_temporal_options.Setting = A.SuggestedSetting;
        elseif any(matches)
            k = find(matches,1);
            task_temporal_options.Setting = C(k).Setting;
        else
            task_temporal_options.Custom = struct('Degree',detrended_degree,'FpassHz',fpass);
        end
        % Stop before processing if the report no longer matches the scans.
        cicada_task_filter_shared_link(roster,task_temporal_options,detrended_degree,fpass);
    else
        warning('The assessment did not suggest a setting. Using your manually chosen settings. Report: %s',assessment_file);
    end
elseif ~isempty(temporal_assessment_file)
    error('Saved task assessment requires task events.');
end
fprintf('Group temporal settings: degree %g, fpass %s Hz\n', ...
    detrended_degree,mat2str(fpass));

%% Optional metadata import (not needed for temporal assessment)
if ~isempty(metadata_file)
    assert(isempty(subject_level_data_table),'Supply a table OR a metadata file.');
    assert(isfile(metadata_file),'Metadata file not found.');
    if isempty(metadata_sheet)
        opts = detectImportOptions(metadata_file);
    else
        opts = detectImportOptions(metadata_file,'Sheet',metadata_sheet);
    end
    assert(ismember('subject',opts.VariableNames),'Metadata requires a subject column.');
    opts = setvartype(opts,'subject','string');
    subject_level_data_table = readtable(metadata_file,opts);
end
if ~isempty(subject_level_data_table)
    assert(ismember('subject',subject_level_data_table.Properties.VariableNames), ...
        'Metadata requires a subject column.');
    assert(~ismember('session',subject_level_data_table.Properties.VariableNames), ...
        'Select the relevant session before passing metadata to Group.');
    subjects_in_table = strtrim(string(subject_level_data_table.subject));
    assert(all(~ismissing(subjects_in_table) & strlength(subjects_in_table)>0), ...
        'Metadata subject identifiers must be nonmissing.');
    for i=1:numel(sub_ids)
        assert(sum(subjects_in_table==string(sub_ids{i}))==1, ...
            'Metadata must match subject %s exactly once.',sub_ids{i});
    end
    subject_level_data_table.subject = cellstr(subjects_in_table);
    [~,loc] = ismember(string(sub_ids(:)),subjects_in_table);
    subject_level_data_table = subject_level_data_table(loc,:);
elseif ~isempty(metadata_file)
    error('The metadata table is empty. Supply one row per subject or omit the file.');
end

%% Run Group CICADA
group_dir = fullfile(group_qc_home,task_name,output_dirname);
cicada_group_qc(cicada_dir, group_qc_home, task_name, output_dirname, ...
    file_tag, voxelwise_scale_flag, smoothing_kernel, fpass, ...
    detrended_degree, redo_melodic, sub_ids, ses_ids, excludes, adjusteds, ...
    compare_tag, task_event_files, subject_level_data_table, ...
    temporal_cleanup_mode, bids_root, run_group_ica, write_qc_checkpoints, ...
    preparation_cache_source, reference_cache_dir, qc_sampling_reference_count, ...
    allow_relocated_scan_qc_cache, task_temporal_mode, task_temporal_options);

% NEXT: Inspect the generated group_qc_table.csv and saved QC figures.
% To open the OPTIONAL 8-metric IC-review dashboard on a desktop MATLAB:
%   group_dir = fullfile(group_qc_home, task_name, output_dirname);
%   cicada_group_qc_dashboard(struct('GroupDir',group_dir,'MetricSet','review'));
% Selecting scans in the dashboard does not approve changes to IC labels.
% CICADA outliers are excluded by default from Group ICA input selection;
% this is not a universal exclusion decision for every downstream analysis.
% Use example_Group_CICADA_Review.m to review scans and draft Methods text.

%% Optional: run Group ICA later (uncomment and run this section separately)
% Use a completed Group run that prepared images, not the QC update after
% Manual changes. If classifications have changed, prepare the images again.
% icaCfg = struct('groupDir',group_dir,'cicadaHome',cicada_dir, ...
%     'redoMelodic',false,'preflightOnly',true);
% I = cicada_group_ica(icaCfg);
% After successful verification, deliberately run Group ICA:
% icaCfg.preflightOnly = false;
% I = cicada_group_ica(icaCfg);

%% Local helpers (no user edits)
function f = candidate_fpass(c,nyquist)
switch string(c.Mode)
    case "none", f = [];
    case {"lowpass","bandpass"}, f = [c.LowHz c.HighHz];
    case "highpass", f = [c.LowHz nyquist];
    otherwise, error('Unsupported advisor filter mode.');
end
end

function yes = same_filter(c,fpass,nyquist)
f = reshape(fpass,1,[]);
if strcmp(c.Mode,'none')
    yes = isempty(f);
elseif strcmp(c.Mode,'highpass')
    yes = numel(f)==2 && f(1)==c.LowHz && isfinite(f(2)) && f(2)>=nyquist;
else
    yes = isequal(f,candidate_fpass(c,nyquist));
end
end
