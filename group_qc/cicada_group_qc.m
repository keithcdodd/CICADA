function cicada_group_qc(cicada_home, group_qc_home, task_name, output_dirname, ...
    file_tag, voxelwise_scale_flag, smoothing_kernel, fpass, detrended_degree, ...
    redo_melodic, sub_ids, ses_ids, excludes, adjusteds, compare_tag, task_event_files, ...
    subject_level_data_table, temporal_cleanup_mode, bids_root, run_group_ica, write_qc_checkpoints, preparation_cache_source, reference_cache_dir, qc_sampling_reference_count, allow_relocated_scan_qc_cache, task_temporal_mode, task_temporal_options)
% function to run group qc
% cicada_home: is the cicada home directory, the general home input folder
% group_qc_home: the general group qc output dir
% output_dirname: what name do you want for your output directory? This
% will end up like the following: group_qc_home/task_name/output_dirname
% task_name: The task id for the group qc data, e.g. 'visual_run-01', or
% 'rest'
% sub_ids, ses_ids, excludes, adjusteds, and
% task_event_files should all be cell arrays of characters of the same number of
% rows. This function will loop through each row of them all and match them
% for the call. 
% file_tag: needs to be unique to the type of denoised/cleaned file you are
% putting together in group qc. e.g., '_auto_', '_manual_', '_8p_'
% compare_tag: similar to file tag, for the file you are comparing against,
% e.g., '8p' being the default

% subject_level_data_table can be empty if you don't want to track subject
% level data information, but otherwise will store subject level data
% information in final group_qc_table.csv which could be helpful in future
% analyses

% voxelwise_scale_flag should be a 1 or a 0. If 1, voxelwise scaling is 
% performed (after detrending, bandpassing, and smoothing). 
% Otherwise, voxelwise scaling is not performed 

% smoothing_kernel: Gaussian smoothing-kernel FWHM in millimeters. The
% default is 1.5 times the mean spatial voxel size (request the default by
% giving a negative value). QC plots are most accurate if no smoothing (or
% minimal smoothing) is applied. Smoothing will otherwise recorrelate
% nearby voxels and noise profiles in QC plots will also bleed more
% together.

% fpass is Hz for optional temporal filtering. For resting-state work,
% [0.008 0.15] is a supported example rather than a universal default.
% Default is no filtering []. Task analyses require an analysis-specific
% filtering choice that preserves frequencies represented in the task model.
%
% detrended_degree is the polynomial detrending degree. Degree 2 remains the
% CICADA default if this input is missing/invalid, including when temporal
% filtering is requested. Temporal operation order is detrend first, then
% optional Butterworth filtering.

% redo_melodic: whether or not to rerun group MELODIC if already run.
% run_group_ica: OPTIONAL, appended last for backward compatibility.
%   true (default): run existing Group ICA/network workflow unchanged.
%   false: stop after Group QC, mask aggregation, and QC-only provenance.
%   QC-only now freezes a producer-verified Group ICA input manifest,
%   allowing a subsequent cicada_group_ica(cfg) call without rerunning QC.
% write_qc_checkpoints: OPTIONAL, false by default.
% reference_cache_dir: OPTIONAL persistent, explicit reference-preparation cache.
%   Stores compressed original and comparison prepared BOLD separately from
%   ephemeral Group data/. Can be shared between iterations; content-verified
%   against source images, mask, processing settings and code. Extra disk
%   storage is required only when enabled. Leave empty to retain legacy.
% allow_relocated_scan_qc_cache: OPTIONAL, false by default. When true,
%   prior per-scan QC records may be reused across absolute-path relocation
%   ONLY after full content/code hashes and support-product role verification.
%   This does NOT relax preparation-cache recipe/chain path identities.
% preparation_cache_source: OPTIONAL explicit previous Group output.
%   Producer-verified unchanged matched preparations can be copied; a
%   mismatch triggers fresh processing of that acquisition only. When
%   write_qc_checkpoints=true, complete per-scan QC records are written,
%   and content-verified unchanged per-scan QC can be reused. Compare/orig
%   image preparation is reused only when reference_cache_dir is provided.
%   Temporal-SD computation is still performed.
%   Cohort outlier flags, metadata joins, sampling and masks are rebuilt.
%   Interrupted checkpoint-enabled attempts can also serve as explicit
%   preparation_cache_source. Stop the old process; use a NEW output name
%   and leave the source at its original path. Individually verified scan
%   records may be reused before the cohort archive exists. No in-place
%   overwrite or reuse of unfinished cohort-level results is authorized.
%   No implicit cache search. Group MELODIC may be reused only after
%   separate content-verified frozen-input attestation.

% sub_ids e.g., {'102', '102', '103'}
% ses_ids e.g., {'01', '02', '01'}
% excludes (either 0 or 1 for exclude) e.g., {'0', '1', '0'}
% adjusteds (either 0 or 1 for manually IC adjusted) e.g., {'0', '1', '0'}
% task_event_files should contain paths to the task_event_file(s)
% (optional), also as a cell array

% temporal_cleanup_mode controls how CICADA subject-level ICA cleanup is
% coordinated with Group CICADA temporal preparation:
%
%   'matched'            default/current candidate:
%                        apply identical temporal transform to original
%                        BOLD and complete melodic_mix before nonaggressive
%                        ICA regression.
%
%   'legacy_sequential'  historical reproduction:
%                        use the existing subject-level cleaned image and
%                        apply Group temporal processing afterward.
%
% This option affects CICADA cleaned data only. Comparison and original
% files retain their existing Group temporal-preparation pathway.

% if no task_event_file_list is given (e.g., it is all resting state) then
% create an empty cell array of chars the same length as sub_id_list
if ~exist('task_event_files', 'var') || isempty(task_event_files)
    task_event_files = cell(size(sub_ids));
    task_event_files(:) = {''}; 
end

if ~exist('subject_level_data_table', 'var') || isempty(subject_level_data_table)
    subject_level_data_table = table(); % no subject level data information, e.g., age, sex...
end

if ~exist('compare_tag', 'var') || isempty(compare_tag)
    compare_tag = '8p'; % just use standard 8p comparison if it is not provided by user
end

if isfile(compare_tag)
    fprintf('Error. You seem to have provided a whole singular compare file, but it needs to be an identifiable tag of a file in the cleaned dir!\n')
    return
end

valid_tags = {'6p', '8p', '9p', '12p', '16p', '18p', '24p', '28p', '30p', '32p', '36p'};
if ~ismember(compare_tag, valid_tags)
    compare_tag = '8p'; % set to default if it is not an appropriate tag
end

% now compare_tag is an appropriate one!
fprintf(['Comparing to ', compare_tag, '.\n'])

% now check that all lists are the same length, and that all are lists of
% char arrays
if ~isequal(length(sub_ids), length(ses_ids), length(excludes), length(adjusteds), length(task_event_files))
    fprintf('Your lists (sub_ids, ses_ids, excludes, adjusteds, task_event_files) exist at different lengths... quitting\n')
    return
end

% Freeze the supplied subject metadata for future changed-scan refreshes.
subject_metadata_snapshot = table();
% check that subject data table works
if ~isempty(subject_level_data_table)

    if ~ismember('subject', subject_level_data_table.Properties.VariableNames)
        fprintf('Your subject level data table is missing the required column called subject ... quitting\n');
        return
    end

    % Check: each requested subject exists exactly once
    for j = 1:length(sub_ids)
        n = sum(strcmp(sub_ids{j}, subject_level_data_table.subject));
        if n < 1
            fprintf('Your subject level data table does not have the required subject id %s... quitting\n', sub_ids{j});
            return
        elseif n > 1
            fprintf('Your subject level data table has more than one of the required subject id %s... quitting\n', sub_ids{j});
            return
        end
    end

    % Reorder and subset to match sub_ids exactly
    [~, loc] = ismember(sub_ids, subject_level_data_table.subject);
    subject_metadata_snapshot = subject_level_data_table(unique(loc,'stable'), :);
    subject_level_data_table = subject_level_data_table(loc, :);

end

test_class = {''};

if ~isequal(class(test_class), class(sub_ids), class(ses_ids), class(excludes), class(adjusteds), class(task_event_files))
    fprintf('Your lists are not all cell arrays \n')
    return
end

if ~isequal(class(test_class{1}), class(sub_ids{1}), class(ses_ids{1}), class(excludes{1}), class(adjusteds{1}), class(task_event_files{1}))
    fprintf('Your lists do not contain all chars (should be cell arrays of characters!) \n')
    return
end

% if no voxelwise_scale_flag exists, make it 0 (no voxelwise_scaling)
if ~exist('voxelwise_scale_flag', 'var') || ~isnumeric(voxelwise_scale_flag)
    voxelwise_scale_flag = 0;
end

% default to no voxelwise scaling, only a 1 will result in doing it. Better
% safe than sorry!
if voxelwise_scale_flag ~= 1
    fprintf('Default no voxelwise scaling will be applied.\n')
    voxelwise_scale_flag = 0;
end

% if no smoothing kernel exists, make it default value
default_smoothing = 0;
smoothing_kernel_is_valid = ...
    exist('smoothing_kernel', 'var') == 1 && ...
    isnumeric(smoothing_kernel) && isreal(smoothing_kernel) && ...
    isscalar(smoothing_kernel) && ...
    ~isnan(smoothing_kernel) && ~isinf(smoothing_kernel) && ...
    smoothing_kernel >= 0;
if ~smoothing_kernel_is_valid
    fprintf('Default smoothing gaussian kernel (FWHM = 1.5x mean spatial voxel size) will be applied\n')
    default_smoothing = 1; % flag to make it the default later on in the function
end


% Conservative 2F policy: retain the historical degree-2 default.
% Harden malformed values so they cannot silently reach DETREND.
detrended_degree_is_valid = ...
    exist('detrended_degree', 'var') == 1 && ...
    isa(detrended_degree, 'double') && isreal(detrended_degree) && ...
    isscalar(detrended_degree) && isfinite(detrended_degree);

if ~detrended_degree_is_valid
    fprintf('Default 2nd degree detrending will be applied\n')
    detrended_degree = 2;
end

% Optional QC-only mode. Preserve previous behavior when omitted.
if ~exist('run_group_ica', 'var') || isempty(run_group_ica)
    run_group_ica = true;
end
valid_ica_toggle = (islogical(run_group_ica) || isnumeric(run_group_ica)) && ...
    isscalar(run_group_ica) && isreal(run_group_ica) && ...
    isfinite(double(run_group_ica)) && ...
    any(double(run_group_ica) == [0 1]);
if ~valid_ica_toggle
    error('CICADA:InvalidGroupICAMode', ...
        'run_group_ica must be a scalar true/false or 1/0.');
end
run_group_ica = logical(run_group_ica);

% Optional lossless checkpoint export. Default is unchanged Group behavior.
if ~exist('write_qc_checkpoints', 'var') || isempty(write_qc_checkpoints)
    write_qc_checkpoints = false;
end
valid_checkpoint_toggle = ...
    (islogical(write_qc_checkpoints) || isnumeric(write_qc_checkpoints)) && ...
    isscalar(write_qc_checkpoints) && isreal(write_qc_checkpoints) && ...
    isfinite(double(write_qc_checkpoints)) && ...
    any(double(write_qc_checkpoints) == [0 1]);
if ~valid_checkpoint_toggle
    error('CICADA:InvalidGroupCheckpointMode', ...
        'write_qc_checkpoints must be a scalar true/false or 1/0.');
end
write_qc_checkpoints = logical(write_qc_checkpoints);
if write_qc_checkpoints
    assert(exist('cicada_group_qc_checkpoint_bundle','file')==2, ...
        ['Opt-in QC checkpoint exporter is missing from the MATLAB path. ', ...
         'Install group_qc/cicada_group_qc_checkpoint_bundle.m first.']);
    assert(exist('cicada_group_scan_qc_cache_v01','file')==2 && ...
        exist('cicada_group_scan_qc_dependencies','file')==2, ...
        'Per-scan QC cache helpers missing from MATLAB path.');
end

% An explicit source Group directory enables matched-preparation reuse only.
% No implicit search or reuse of historical outputs. Require a complete,
% previously published producer recipe for each requested processed scan.
if ~exist('preparation_cache_source', 'var') || isempty(preparation_cache_source) || ...
        (isstring(preparation_cache_source) && isscalar(preparation_cache_source) && ...
        strlength(preparation_cache_source)==0)
    preparation_cache_source = '';
else
    assert(ischar(preparation_cache_source) || ...
        (isstring(preparation_cache_source) && isscalar(preparation_cache_source)), ...
        'preparation_cache_source must be a directory path or empty.');
    preparation_cache_source = char(string(preparation_cache_source));
    assert(isfolder(preparation_cache_source), ...
        'Prepared cache source Group directory does not exist.');
    assert(exist('cicada_group_preparation_cache_v02','file')==2, ...
        'Prepared-cache helper missing from MATLAB path.');
end

source_requires_archive=true;
if ~isempty(preparation_cache_source) && write_qc_checkpoints
    source_requires_archive=cicada_group_attempt_checkpoint('source',preparation_cache_source);
    if ~source_requires_archive
        fprintf('Explicit interrupted Group source: individually verified scan records only.\n');
    end
end

% Reference cache is fully opt-in. A shared directory can serve several
% iterations, without silently creating large 4D copies in Group outputs.
if ~exist('reference_cache_dir','var') || isempty(reference_cache_dir)
    reference_cache_dir='';
else
    assert(ischar(reference_cache_dir) || ...
        (isstring(reference_cache_dir) && isscalar(reference_cache_dir)), ...
        'reference_cache_dir must be an explicit directory path.');
    reference_cache_dir=char(string(reference_cache_dir));
    assert(exist('cicada_group_reference_cache_v01','file')==2, ...
        'Reference-cache helper missing from MATLAB path.');
end

% Task advisor: default assess when task events are supplied. Never changes
% temporal parameters. 'preflight' returns before normal Group image I/O.
% 'off' opts out. SharedAssessment can link a verified multi-run assessment.
if ~exist('task_temporal_mode','var') || isempty(task_temporal_mode)
    task_temporal_mode = "auto";
end
if ~exist('task_temporal_options','var') || isempty(task_temporal_options)
    task_temporal_options=struct();
end
assert(isstruct(task_temporal_options)&&isscalar(task_temporal_options));
task_temporal_mode = string(task_temporal_mode);
assert(isscalar(task_temporal_mode) && ~ismissing(task_temporal_mode) && ...
    ismember(task_temporal_mode,["auto","off","preflight","assess"]), ...
    'task_temporal_mode must be auto, off, preflight, or assess.');
advisor_rest = strcmpi(task_name,'rest') && ...
    all(strlength(string(task_event_files))==0);
if task_temporal_mode=="auto"
    task_temporal_mode="off";
    if any(strlength(string(task_event_files))>0), task_temporal_mode="assess"; end
end
sharedLink=[];
advisorLinkFile='';
advisorReportFile='';
if isfield(task_temporal_options,'Decision')
    assert(isfield(task_temporal_options,'SharedAssessment') && strlength(string(task_temporal_options.SharedAssessment))>0, ...
        'Explicit decision requires a saved shared/preflight assessment.');
end
if isfield(task_temporal_options,'SharedAssessment') && strlength(string(task_temporal_options.SharedAssessment))>0
    assert(task_temporal_mode=="assess" && ~advisor_rest,'Shared assessment requires task assess mode.');
    T=cicada_task_filter_group_roster(cicada_home,task_name,sub_ids,ses_ids,excludes,task_event_files);
    requestedFpass=[]; if exist('fpass','var'), requestedFpass=fpass; end
    sharedLink=cicada_task_filter_shared_link(T,task_temporal_options,detrended_degree,requestedFpass);
    clear T
end

if task_temporal_mode=="preflight"
    if advisor_rest
        fprintf('Task temporal advisor: resting-state skip. No output created.\n');
        return
    end
    T = cicada_task_filter_group_roster(cicada_home,task_name, ...
        sub_ids,ses_ids,excludes,task_event_files);
    report_dir = fullfile(group_qc_home,task_name, ...
        [char(output_dirname) '_task_temporal_assessment']);
    R = cicada_task_temporal_advisor(struct('Roster',T,'OutputDir',report_dir));
    fprintf('Task temporal advisor: %s | %s\n',char(R.Status),report_dir);
    if strlength(R.SuggestedSetting)>0
        fprintf('Conditional suggestion: %s (not applied).\n',char(R.SuggestedSetting));
    end
    return
end

% set up folders for outputs:
% Create output_dir, if it does not already exist:
output_dir = fullfile(group_qc_home, task_name, output_dirname); % because they should ALL be the same, and specified to task
if ~isempty(preparation_cache_source)
    sourceCanonical=char(java.io.File(preparation_cache_source).getCanonicalPath());
    outputCanonical=char(java.io.File(output_dir).getCanonicalPath());
    assert(~strcmp(sourceCanonical,outputCanonical) && ...
        ~startsWith(outputCanonical,[sourceCanonical filesep]) && ...
        ~startsWith(sourceCanonical,[outputCanonical filesep]), ...
        'Group cache source and new output must be separate, non-nested directories.');
end
% Fail closed BEFORE any existing Group folders or products are modified.
% Reuse/replacement can be added later only with explicit safeguards.
if isfolder(output_dir)
    existing = dir(output_dir);
    existing = existing(~ismember({existing.name}, {'.','..'}));
    if ~isempty(existing)
        error('CICADA:GroupOutputExists', ...
            ['Refusing to modify nonempty Group output: %s\n', ...
             'Choose a new output_dirname; existing outputs remain untouched.'], ...
            output_dir);
    end
else
    [made, mkdirMsg] = mkdir(output_dir);
    assert(made, 'Cannot create Group output directory: %s', mkdirMsg);
end

if write_qc_checkpoints
    cicada_group_attempt_checkpoint('start',output_dir);
end

% Optional assessment in a normal Group run. Never change the requested
% detrending/filter settings, and do not interrupt image processing if a
% conditional advisory report cannot be generated.
if task_temporal_mode=="assess" && ~advisor_rest
    try
        report_dir = fullfile(output_dir,'task_temporal_assessment');
        if isempty(sharedLink)
            T = cicada_task_filter_group_roster(cicada_home,task_name, ...
                sub_ids,ses_ids,excludes,task_event_files);
            R = cicada_task_temporal_advisor(struct('Roster',T,'OutputDir',report_dir));
            advisorReportFile=fullfile(report_dir,'assessment.json');
            fprintf('Task temporal advisor: %s | %s (no settings applied).\n',char(R.Status),report_dir);
        else
            mkdir(report_dir);
            advisorLinkFile=fullfile(report_dir,'shared_assessment_link.json');
            fid=fopen(advisorLinkFile,'w'); assert(fid>=0);
            c=onCleanup(@()fclose(fid)); fprintf(fid,'%s\n',jsonencode(sharedLink,'PrettyPrint',true)); clear c
            fprintf('Task temporal advisor: verified shared assessment link; requested settings unchanged.\n');
        end
    catch ME
        if ~isempty(sharedLink), rethrow(ME); end
        warning('CICADA:TaskTemporalAssessmentUnavailable', ...
            'Advisor unavailable; requested Group settings unchanged: %s',ME.message);
    end
    clear T R report_dir
end

% Optional human-readable cache audit. Core per-scan cache status and
% reasons are also recorded in Group_QC.Provenance.Runs. A missing TSV
% must never invalidate otherwise valid scientific processing.
cache_events_file = fullfile(output_dir,'group_cache_events.tsv');
cache_events_enabled = false;
[cache_fid,cache_msg] = fopen(cache_events_file,'w');
if cache_fid>=0
    header_count=fprintf(cache_fid, ...
        'scan_key\tpreparation\tpreparation_detail\tqc\tqc_detail\n');
    close_status=fclose(cache_fid);
    cache_events_enabled=(header_count>0 && close_status==0);
    if ~cache_events_enabled
        cache_msg='TSV header write or close failed';
    end
end
if ~cache_events_enabled
    warning('CICADA:OptionalCacheAuditUnavailable', ...
        ['Optional Group cache-events TSV unavailable (%s). ', ...
         'Continuing; cache decisions remain in Group QC provenance.'], ...
        cache_msg);
end

% Preserve the historical double-pair filter input contract, while making
% malformed requests explicit before subject processing.
fpass_is_valid = ...
    exist('fpass', 'var') == 1 && ...
    isa(fpass, 'double') && isreal(fpass) && ...
    numel(fpass) == 2 && all(isfinite(fpass(:)));

if ~fpass_is_valid
    if exist('fpass', 'var') == 1 && ~isempty(fpass)
        fprintf(['Temporal filter input is not a finite double [low high] ', ...
            'pair; no temporal filtering will be applied.\n']);
    end
    fpass = [];
else
    fpass = reshape(fpass, 1, 2);
end

%% Group CICADA temporal-cleanup strategy

if ~exist('temporal_cleanup_mode', 'var') || ...
        isempty(temporal_cleanup_mode)

    temporal_cleanup_mode = 'matched';

end

if isstring(temporal_cleanup_mode) && ...
        isscalar(temporal_cleanup_mode)

    temporal_cleanup_mode = ...
        char(temporal_cleanup_mode);

end

if ~ischar(temporal_cleanup_mode)

    error([ ...
        'temporal_cleanup_mode must be ''matched'' or ', ...
        '''legacy_sequential''.']);

end

temporal_cleanup_mode = ...
    lower(strtrim(temporal_cleanup_mode));

% Convenience alias
if strcmp(temporal_cleanup_mode, 'legacy')
    temporal_cleanup_mode = 'legacy_sequential';
end

valid_temporal_cleanup_modes = { ...
    'matched', ...
    'legacy_sequential'};

if ~ismember( ...
        temporal_cleanup_mode, ...
        valid_temporal_cleanup_modes)

    error([ ...
        'temporal_cleanup_mode must be ''matched'' or ', ...
        '''legacy_sequential''.']);

end

fprintf( ...
    'Group CICADA temporal cleanup mode: %s\n', ...
    temporal_cleanup_mode);

if ~isempty(preparation_cache_source)
    assert(strcmp(temporal_cleanup_mode,'matched') && ...
        (~isempty(fpass) || detrended_degree > 0), ...
        'Preparation cache supports only matched runs with a temporal transform.');
end

% Make separate photo folders, so it is easier to just scroll through them
% all in the future. There is only 8p compare if auto, but 8p and auto if
% manual 

% initialize keeping track of data issues
data_notes_columnNames = {'Subject', 'Session', 'Task', 'Type', 'Note'};
data_notes_types = {'string', 'string', 'string', 'string', 'string'};
data_notes = table('Size', [0, length(data_notes_columnNames)], 'VariableNames', data_notes_columnNames, 'VariableTypes', data_notes_types);
data_notes_iter = 1;

% go into first participant's info to extract the correct naming, just compare to 8p here for ease:
first_task_dir = [cicada_home, '/sub-', sub_ids{1}, '/ses-', ses_ids{1}, '/', task_name];
compare_image_info = dir([first_task_dir, '/qc/sub*ses*task*', file_tag, '*vs*', compare_tag, '*qc_plots.jpg']); % specific to file tag of interest, can be multiples


comparison_only = 0; % to change in following if else statement
orig_only = 0; % to change in following if else statement
% make sure that the dir call actually found the file(s) of images that
% compare to your cleaned file of interest (given the file tag)
if size(compare_image_info,1) == 0
    % check if it exists as a compare only instead
    compare_image_compareonly_info = dir([first_task_dir, '/qc/sub*ses*task*vs*', file_tag, '*qc_plots.jpg']); 

    if size(compare_image_compareonly_info,1) == 0
        % check if it exists as orig only
        if matches(file_tag, 'orig')
            orig_only = 1; % so now we will not use a photo directory for orig only
        else
            fprintf(['Could not find a compare file match at task directory at ', first_task_dir, '/qc/ \nIs your file_tag correct, or does the task dir not exist?\n'])
            return;
        end
    else
        % OK, so the group qc is being run on a file type that has only
        % ever been used as a comparison
        comparison_only = 1;
    end
end

% Ok, NOW this should make appropriate photo folders. If it is comparison
% only or orig only, then do not need (e.g., 8p)
if comparison_only == 0 && orig_only == 0
    for h = 1:size(compare_image_info,1)
    comparison_tag = extractBetween(compare_image_info(h).name, [task_name, '_'], '_qc_plots.jpg');
    comparison_tag = comparison_tag{:};
    photo_fol = [output_dir, '/qc_photos_', comparison_tag];
    qc_photo_fols{h} = photo_fol; % for potential use for later for copy and paste
        if not(isfolder(photo_fol))
            mkdir(photo_fol)
        else
            rmdir(photo_fol, 's')
            mkdir(photo_fol)
        end
    end
end

% Create a data folder, don't delete old one
data_dir = [output_dir, '/data'];
if isfolder(data_dir)
    rmdir(data_dir, 's')
end
mkdir(data_dir)

% Now go into first cleaned_dir in order to extract if these are CICADA
% files or not
first_cleaned_dir = [first_task_dir, '/cleaned'];

% Do not relocate masks from subject-level cleaned/ folders.
% File selection below is tag-specific; Group QC must not mutate inputs.

first_image_info = cicada_find_files( ...
    fullfile(first_cleaned_dir, ['*', file_tag, '*.nii.gz']));

if size(first_image_info,1) ~= 1
    fprintf(['File tag ', file_tag, ', is either not specific enough to only grab one file, or grabs no files. \n'])
    return;
end

% grab tr, which can be relevant for melodic 
first_image_nifi_info = niftiinfo([first_image_info.folder, '/', first_image_info.name]);
tr = first_image_nifi_info.PixelDimensions(4); % for use later with melodic
voxel_size = mean(first_image_nifi_info.PixelDimensions(1:3));

if default_smoothing == 1
   smoothing_kernel = 1.5 * voxel_size; % default is 1.5 times the mean spatial voxel size
   fprintf(['Will smooth at FWHM of 1.5x mean spatial voxel size: ', num2str(smoothing_kernel) ,' mm.\n'])
end

if contains(first_image_info.name, 'CICADA')
    cicada = 1; % mark if these will be CICADA files or not, important for qc tables
else
    cicada = 0;
end

% the following block is needed for later (like making group melodic look
% easy to follow with a nice mni background image):
cicada_group_qc_dir = fileparts(mfilename('fullpath')); % this gives current script path
cd([cicada_group_qc_dir, '/..'])
cicada_path = pwd;
gm_mni_prob_file = [cicada_path, '/templates/mni_icbm152_nlin_asym_09c/mni_icbm152_gm_tal_nlin_asym_09c.nii.gz'];
background_file = [cicada_path, '/templates/mni_icbm152_nlin_asym_09c/mni_icbm152_t1_tal_nlin_asym_09c.nii.gz'];
network_file = [cicada_home, '/templates/network_template_', task_name, '.nii.gz'];

% convert gm probability into a mask at .67
%gm_mni_prob = niftiread(gm_mni_prob_file);
%gm_mni_thresh = gm_mni_prob_file > 0.67;
gm_mni_thresh_info = niftiinfo(gm_mni_prob_file);
gm_mni_thresh_info.Datatype = 'uint8'; % in case I want to write it out as a file later

% initialize struct to store all information:
Group_QC = struct;


%% GroupCICADA processing provenance

Group_QC.Provenance = struct();

Group_QC.Provenance.ProvenanceSchemaVersion = '1.0';

Group_QC.Provenance.Pipeline = struct( ...
    'Name', 'CICADA', ...
    'Stage', 'GroupCICADA', ...
    'Repository', 'https://github.com/keithcdodd/CICADA', ...
    'Git', cicada_git_provenance(mfilename('fullpath')));

Group_QC.Provenance.StartedAtLocal = char(datetime( ...
    "now", "Format", "yyyyMMdd'T'HHmmss"));

% Opt-in QC cache relocation. Legacy calls stay strict by default.
if ~exist('allow_relocated_scan_qc_cache','var') || ...
        isempty(allow_relocated_scan_qc_cache)
    allow_relocated_scan_qc_cache=false;
end
assert(islogical(allow_relocated_scan_qc_cache) && ...
    isscalar(allow_relocated_scan_qc_cache), ...
    'allow_relocated_scan_qc_cache must be scalar logical.');

Group_QC.Provenance.Configuration = struct( ...
    'TaskName', task_name, ...
    'InputFileTag', file_tag, ...
    'ComparisonTag', compare_tag, ...
    'SmoothingFWHMmm', smoothing_kernel, ...
    'VoxelwiseScalingEnabled', logical(voxelwise_scale_flag), ...
    'AllowRelocatedScanQCCache',logical(allow_relocated_scan_qc_cache), ...
    'PreparationCacheSource',preparation_cache_source, ...
    'SourceRequiresArchivedCheckpoint',source_requires_archive);

% Keep exact input metadata types and values across review iterations.
Group_QC.SubjectLevelDataTable = subject_metadata_snapshot;

Group_QC.temporal_cleanup_mode = ...
    temporal_cleanup_mode;

% 2F temporal-processing provenance. Per-run TR/Nyquist/effective-cutoff
% details are also available from cicada_temporal_transform.temporal_info.
Group_QC.temporal_operation_order = 'detrend_then_filter';
Group_QC.temporal_detrend_degree = detrended_degree;
Group_QC.temporal_requested_fpass_hz = fpass;
Group_QC.temporal_filter_family = 'Butterworth';
Group_QC.temporal_filter_prototype_order = 2;
Group_QC.temporal_filter_representation = 'transfer_function_ba';
Group_QC.temporal_zero_phase_method = 'filtfilt';

% because not all instances might work, we should keep our own counter
% within the for loop 
m = 1;
bd = 1;
cicada_dir = cicada_home; % just for naming
num_runs = length(sub_ids);
bad_data_prefixes = {}; % initialize
% Incremental Group QC: process only changed runs, but preserve the
% original frozen-cohort correlation sampling contract. Absent in ordinary
% Group CICADA calls, so legacy behavior remains unchanged.
if ~exist('qc_sampling_reference_count','var') || isempty(qc_sampling_reference_count)
    qc_sampling_reference_count = num_runs;
end
assert(isnumeric(qc_sampling_reference_count) && ...
    isscalar(qc_sampling_reference_count) && ...
    isfinite(qc_sampling_reference_count) && ...
    qc_sampling_reference_count == floor(qc_sampling_reference_count) && ...
    qc_sampling_reference_count >= num_runs, ...
    'Invalid frozen reference-cohort sample count.');
samps = max([500, round(10000/qc_sampling_reference_count)]);
for idx = 1:num_runs
    sub_id = sub_ids{idx};
    ses_id = ses_ids{idx};
    bad_data = excludes{idx}; % needs to be '1' for bad data, or '0' for OK data
    manually_adjusted = adjusteds{idx}; % needs to be '1' for manually adjsuted, '0' for not
    task_event_file = task_event_files{idx};

    if ~isempty(subject_level_data_table)
        curr_demographics = subject_level_data_table(idx, :);
        curr_demographics.subject = [];
    else
        curr_demographics = table();
    end

    fprintf('\n[%d/%d] Group scan: sub-%s ses-%s task-%s\n', ...
        idx,num_runs,sub_id,ses_id,task_name)

    % if bad data, whole run needs to be skipped and not included in qc
    % (use continue)
    if ~strcmp(bad_data, '0')
        % this is bad data from the get go (recognized previously, like
        % with mriqc, or at time of scan), do not include in group qc
        % analysis
        bad_data_prefixes{bd} = ['sub-', sub_id, '_ses-', ses_id, '_task-', task_name];
        bd = bd + 1; % Retain every user-preexcluded run in provenance.
        data_notes{data_notes_iter, :} = {sub_id, ses_id, task_name, 'Excluded', 'Marked to Exclude by User Before Denoising'};
        data_notes_iter = data_notes_iter + 1; % increment for table
        fprintf(['   Sub ', sub_id, ' ses ', ses_id, ' task ', task_name, ' was marked as bad data. Skipping...\n'])
        continue;
    end

    % Make sure task directory exists
    task_dir = [cicada_dir, '/sub-', sub_id, '/ses-', ses_id, '/', task_name];
    if ~isfolder(task_dir)
        fprintf(['   Cannot find task directory at ', task_dir, '. Skipping...\n'])
        continue;
    end

    % look for funcmask
    funcmask = [task_dir, '/funcmask.nii.gz'];
    if ~isfile(funcmask)
        fprintf(['   Cannot find funcmask at ', task_dir, '. Skipping...\n'])
        continue;
    end

    % cicada type determines if we default from pulling from cleaned_auto
    % or cleaned_manual. Manually adjusted ('1') would mean pull from manual too.
    cleaned_dir = [task_dir, '/cleaned'];

    % then, test if desired cleaned dir exists
    if ~isfolder(cleaned_dir)
        fprintf(['   Cannot find designated cleaned_dir at ', cleaned_dir, '. Skipping...\n'])
        continue;
    end

    % Do not relocate masks from subject-level cleaned/ folders.
    % Source products are read-only inputs to Group QC.

    % if manually adjusted, will need to pull from manual for this task
    % instance

    % first grab general file tag and see if it contains CICADA in it:
    test_cleaned_file_info = cicada_find_files( ...
        fullfile(cleaned_dir, ['*', file_tag, '*.nii.gz']));


    % make sure only one file is grabbed
    if size(test_cleaned_file_info,1) ~= 1
        fprintf('Either your file_tag is not specific enough (grabs more than one file) OR no files match with file_tag\n')
        return;
    end

    if contains(test_cleaned_file_info.name, '_CICADA_')
        % This confirms we are working with CICADA data, and thus should
        % check if manually adjusted is the preferred usage
        if ~strcmp(manually_adjusted, '0')
            % this was manually adjusted, grab manual version
            cleaned_file_info = cicada_find_files( ...
                fullfile(cleaned_dir, '*CICADA*manual*.nii.gz'));
            data_notes{data_notes_iter, :} = {sub_id, ses_id, task_name, 'Manually Adjusted', 'Manual IC classification performed by User, with manual denoising used instead of automated because of better denoising performance.'};
            data_notes_iter = data_notes_iter + 1; % increment for table

            % make sure only one file is grabbed
            if size(cleaned_file_info,1) ~= 1
                fprintf('Do you have more than one CICADA*manual*.nii.gz file somehow?\n')
                return;
            end

            % grab compare cleaning file now, will help find outliers
            compare_clean = readtable([task_dir, '/ic_manual_selection/compare_manual_cleaning.csv'], "ReadRowNames",true);

            % grab the IC decisions:
            IC_selection_file = fullfile( ...
                task_dir, ...
                'ic_manual_selection', ...
                'manual_noise_dist_ICs.csv');

            IC_selection_text = strtrim(fileread(IC_selection_file));

            % need increased GM, Smoothing Retention, best power overlap,
            % and decreased FD and DVARS
            poorly_improved = (compare_clean{"GM", "Percent_Change"} < 0) | (compare_clean{"Smoothing_Retention", "Percent_Change"} < 0) | ...
                (compare_clean{"best_power_overlap_norm", "Percent_Change"} < 0) | ((compare_clean{"FD_Corr", "Percent_Change"} > 0) & ...
                (compare_clean{"DVARS_Corr", "Percent_Change"} > 0));

            % Manual is the selected image, but either Auto or Manual may
            % satisfy the IC-selection improvement screen. Preserve the
            % selected-Manual warning separately for QC review.
            auto_compare_file = fullfile(task_dir, 'ic_auto_selection', 'compare_auto_cleaning.csv');
            assert(isfile(auto_compare_file), ...
                'Manual Group QC requires the Auto improvement report: %s', auto_compare_file);
            auto_compare = readtable(auto_compare_file, 'ReadRowNames', true);
            auto_poorly_improved = (auto_compare{"GM", "Percent_Change"} < 0) | ...
                (auto_compare{"Smoothing_Retention", "Percent_Change"} < 0) | ...
                (auto_compare{"best_power_overlap_norm", "Percent_Change"} < 0) | ...
                ((auto_compare{"FD_Corr", "Percent_Change"} > 0) & ...
                 (auto_compare{"DVARS_Corr", "Percent_Change"} > 0));
            improvement_screen_failed = logical(poorly_improved && auto_poorly_improved);
        else
            % else, use file_tag, it was not manually adjusted, auto cicada
            cleaned_file_info = test_cleaned_file_info;

            % grab compare cleaning file now, will help find outliers
            compare_clean = readtable([task_dir, '/ic_auto_selection/compare_auto_cleaning.csv'], "ReadRowNames",true);

            % grab the IC decisions:
            IC_selection_file = fullfile( ...
                task_dir, ...
                'ic_auto_selection', ...
                'auto_noise_dist_ICs.csv');

            IC_selection_text = strtrim(fileread(IC_selection_file));

            % need increased GM, Smoothing Retention, best power overlap,
            % and decreased FD and DVARS
            poorly_improved = (compare_clean{"GM", "Percent_Change"} < 0) | (compare_clean{"Smoothing_Retention", "Percent_Change"} < 0) | ...
                (compare_clean{"best_power_overlap_norm", "Percent_Change"} < 0) | ((compare_clean{"FD_Corr", "Percent_Change"} > 0) & ...
                (compare_clean{"DVARS_Corr", "Percent_Change"} > 0));
            improvement_screen_failed = logical(poorly_improved);

        end

    else

        % This is not a CICADA file, so CICADA-specific improvement criteria
        % do not apply.
        cleaned_file_info = test_cleaned_file_info;
        poorly_improved = false;
        improvement_screen_failed = false;

    end

    cleaned_file = [cleaned_file_info.folder, '/', cleaned_file_info.name];
    cleaned_dir = cleaned_file_info.folder;

    % And get a helpful cleaned_file_tag 
    cleaned_file_tag = extractBetween(cleaned_file_info.name, [task_name, '_'], '_bold.nii.gz');
    cleaned_file_tag = cleaned_file_tag{:};

    % Also grab the orig file and compare file
    orig_file_info = cicada_find_files( ...
        fullfile(cleaned_dir, '*_orig_*.nii.gz'));
   % make sure only one file is grabbed
    if size(orig_file_info,1) ~= 1
        fprintf('Are there no _orig_ files (or more than one) in cleaned dir?\n')
        return;
    end
    orig_file = [orig_file_info.folder, '/', orig_file_info.name];

    compare_file_info = cicada_find_files( ...
        fullfile(cleaned_dir, ['sub*ses*task*', task_name, '*_' compare_tag, '_*.nii.gz'])); % need to make sure this is not the same as cleaned file
    % make sure only one file is grabbed
    if size(compare_file_info,1) ~= 1
        fprintf(['Are there no _', compare_tag, '_ files (or more than one) in cleaned dir? Check naming conventions!\n'])
        return;
    end
    compare_file = [compare_file_info.folder, '/', compare_file_info.name];

    % Now, apply detrending and smoothing to cleaned file, orig, and compare and copy/write it to data_dir
    % smoothing kernel is FWHM mm, as this is then properly converted
    % within the detrend_filter_smooth function
    %% Prepare CICADA cleaned data for Group analysis
    % Only the matched branch currently supports producer-attested recipes.
    producer_ticket = [];
    producer_recipe_file = '';
    preparation_cache_hit = false;
    preparation_cache_receipt = '';
    preparation_cache_miss_reason = '';
    fprintf('Detrending, Filtering, & Smoothing Cleaned Data and Copying to Group Data Folder...\n')
    temporal_transform_requested = ...
        ~isempty(fpass) || ...
        (isnumeric(detrended_degree) && ...
         ~isempty(detrended_degree) && ...
         detrended_degree > 0);

    if cicada == 1 && ...
            strcmp(temporal_cleanup_mode, 'matched') && ...
            temporal_transform_requested

        % Validate the processing mask's geometry, not just its dimensions.
        cicada_assert_nifti_geometry(orig_file, funcmask);
        source_header = niftiinfo(orig_file);
        assert(numel(source_header.ImageSize) >= 4, ...
            'Expected a 4D Group source BOLD.');

        % Producer-time fingerprints MUST precede the matched transform.
        recipe_dir = fullfile(output_dir, 'preparation_recipes');
        if ~isfolder(recipe_dir)
            [made, mkdirMsg] = mkdir(recipe_dir);
            assert(made, 'Cannot create recipe directory: %s', mkdirMsg);
        end
        recipe_name = sprintf( ...
            'sub-%s_ses-%s_task-%s_matched_recipe.json', ...
            sub_id, ses_id, task_name);
        recipe_cfg = struct();
        recipe_cfg.recipePath = fullfile(recipe_dir, recipe_name);
        recipe_cfg.preparationOutputDir = data_dir;
        recipe_cfg.run = struct( ...
            'Subject', sub_id, 'Session', ses_id, ...
            'Task', task_name, 'ProcessedRunIndex', m, ...
            'SourceImageSize', source_header.ImageSize, ...
            'SourceTRSec', source_header.PixelDimensions(4), ...
            'SourceVoxelSizeMM', source_header.PixelDimensions(1:3), ...
            'SourceAffineT', source_header.Transform.T);
        recipe_cfg.inputs = struct( ...
            'OriginalCopyBOLD', orig_file, ...
            'FullMelodicMix', fullfile(task_dir, 'melodic', 'melodic_mix'), ...
            'NoiseSelection', IC_selection_file, ...
            'FunctionalMask', funcmask);
        recipe_cfg.codeFiles = struct( ...
            'MatchedWrapper', which('cicada_group_matched_prepare'), ...
            'MatchedCleaner', which('cicada_matched_temporal_cleanup'), ...
            'TemporalTransform', which('cicada_temporal_transform'), ...
            'SpatialSmoothing', which('cicada_spatial_smooth_write'), ...
            'GeometryValidator', which('cicada_assert_nifti_geometry'), ...
            'SmoothingConversion', which('cicada_fwhm_mm_to_sigma_vox'), ...
            'HashingHelper', which('cicada_task_glm_sha256'), ...
            'FSLCommandWrapper', which('call_fsl'));
        fslregfilt = fullfile(getenv('FSLDIR'),'bin','fsl_regfilt');
        if isfile(fslregfilt)
            recipe_cfg.codeFiles.FSLRegfiltExecutable = fslregfilt;
        end
        if voxelwise_scale_flag == 1
            recipe_cfg.codeFiles.VoxelwiseScale = which('voxelwise_scale');
        end
        recipe_cfg.requestedProcessing = struct( ...
            'EffectiveProcessingPath', 'matched_temporal_ica', ...
            'DetrendDegree', detrended_degree, ...
            'RequestedFrequencyRangeHz', fpass, ...
            'GaussianFWHMmm', smoothing_kernel, ...
            'VoxelwiseScalingEnabled', logical(voxelwise_scale_flag), ...
            'ProcessingMaskRole', 'broad_funcmask_not_analysis_quality', ...
            'FSLOutputType', getenv('FSLOUTPUTTYPE'), ...
            'FSLDirectory', getenv('FSLDIR'));
        if ~isempty(advisorLinkFile)
            % Separate small advisory evidence; NOT a BOLD cache dependency.
            recipe_cfg.advisorSelectionLink=advisorLinkFile;
        end
        if ~isempty(preparation_cache_source)
            cacheCfg = struct('SourceGroupDir',preparation_cache_source, ...
                'RecipeConfig',recipe_cfg,'WriteOutput',true);
            reuse = cicada_group_preparation_cache_v02(cacheCfg);
            if reuse.Eligible
                cleaned_file = char(reuse.PreparedBOLD);
                cleaned_temporal_info = reuse.ActualTemporal;
                producer_recipe_file = char(reuse.ProducerRecipeFile);
                preparation_cache_hit = true;
                preparation_cache_receipt = char(reuse.ReceiptFile);
            else
                preparation_cache_miss_reason = reuse.Reason;
            end
        end
        if ~preparation_cache_hit
            fprintf('  Preparing matched temporal/ICA cleaned BOLD...\n');
            producer_ticket = cicada_group_producer_recipe_v01('begin',recipe_cfg);
            [cleaned_file, cleaned_temporal_info] = ...
                cicada_group_matched_prepare( ...
                    orig_file, cleaned_file, task_dir, funcmask, data_dir, ...
                    smoothing_kernel, fpass, detrended_degree, IC_selection_text);
        end

    else

        if cicada == 1 && ...
                strcmp(temporal_cleanup_mode, 'legacy_sequential')

            fprintf([ ...
                'Preparing CICADA cleaned data with LEGACY SEQUENTIAL ', ...
                'temporal processing...\n']);

        elseif cicada == 1 && ...
                strcmp(temporal_cleanup_mode, 'matched') && ...
                ~temporal_transform_requested

            fprintf([ ...
                'No detrending or temporal filtering requested; ', ...
                'reusing subject-level ICA cleanup before spatial ', ...
                'Group preparation.\n']);

        else

            fprintf([ ...
                'Preparing cleaned data with standard Group temporal ', ...
                'processing...\n']);

        end

        [cleaned_file, cleaned_temporal_info] = ...
            detrend_filter_smooth( ...
                cleaned_file, ...
                funcmask, ...
                data_dir, ...
                smoothing_kernel, ...
                fpass, ...
                detrended_degree);

    end
    % Independent reference-preparation cache. Changed Manual selection
    % invalidates CLEANED preparation/QC, but not the unchanged original or
    % comparison image preparation. QC pairs remain joint and are never
    % independently reused just because reference preparation hit.
    compare_ref_hit=false;
    orig_ref_hit=false;
    compare_ref_status='cache disabled';
    orig_ref_status='cache disabled';
    compare_ref_cfg=struct();
    orig_ref_cfg=struct();
    if ~isempty(reference_cache_dir)
        ref_common=struct( ...
            'CacheDir',reference_cache_dir, ...
            'ScanKey',sprintf('sub-%s_ses-%s_task-%s',sub_id,ses_id,task_name), ...
            'FunctionalMask',funcmask, ...
            'SmoothingFWHMmm',smoothing_kernel, ...
            'FpassHz',fpass, ...
            'DetrendDegree',detrended_degree, ...
            'VoxelwiseScaleFlag',voxelwise_scale_flag, ...
            'DestinationDir',data_dir);
        compare_ref_cfg=ref_common;
        compare_ref_cfg.Kind='comparison';
        compare_ref_cfg.SourceBOLD=compare_file;
        orig_ref_cfg=ref_common;
        orig_ref_cfg.Kind='original';
        orig_ref_cfg.SourceBOLD=orig_file;
        % Required source/hash failures should stop; missing/corrupt cache
        % images should simply be treated as misses by the helper.
        compare_reuse=cicada_group_reference_cache_v01('lookup',compare_ref_cfg);
        orig_reuse=cicada_group_reference_cache_v01('lookup',orig_ref_cfg);
        compare_ref_hit=compare_reuse.Hit;
        orig_ref_hit=orig_reuse.Hit;
        compare_ref_status=compare_reuse.Reason;
        orig_ref_status=orig_reuse.Reason;
        if compare_ref_hit, compare_file=char(compare_reuse.PreparedBOLD);end
        if orig_ref_hit, orig_file=char(orig_reuse.PreparedBOLD);end
    end

    if ~compare_ref_hit
        fprintf('Preparing Group comparison image...\n');
        compare_file=detrend_filter_smooth(compare_file,funcmask, ...
            data_dir,smoothing_kernel,fpass,detrended_degree);
    end
    if ~orig_ref_hit
        fprintf('Preparing Group original image...\n');
        orig_file=detrend_filter_smooth(orig_file,funcmask, ...
            data_dir,smoothing_kernel,fpass,detrended_degree);
    end

    if voxelwise_scale_flag == 1
        fprintf('Performing Voxel-wise Scaling to Mean 100\n')
        if ~preparation_cache_hit
            cleaned_file=voxelwise_scale(cleaned_file);
        end
        if ~compare_ref_hit
            compare_file=voxelwise_scale(compare_file);
        end
        if ~orig_ref_hit
            orig_file=voxelwise_scale(orig_file);
        end
    end

    if ~isempty(reference_cache_dir)
        if ~compare_ref_hit
            try
                compare_ref_cfg.PreparedBOLD=compare_file;
                saved=cicada_group_reference_cache_v01('save',compare_ref_cfg);
                compare_ref_status=saved.Reason;
            catch ME
                compare_ref_status=['optional save failed: ' ME.message];
                warning('CICADA:OptionalReferenceCacheSave', ...
                    'Comparison reference-cache save failed: %s',ME.message);
            end
        end
        if ~orig_ref_hit
            try
                orig_ref_cfg.PreparedBOLD=orig_file;
                saved=cicada_group_reference_cache_v01('save',orig_ref_cfg);
                orig_ref_status=saved.Reason;
            catch ME
                orig_ref_status=['optional save failed: ' ME.message];
                warning('CICADA:OptionalReferenceCacheSave', ...
                    'Original reference-cache save failed: %s',ME.message);
            end
        end
    end
    fprintf('  Reference prep: comparison=%s; original=%s\n', ...
        char(string(compare_ref_status)),char(string(orig_ref_status)));


    %% Record effective processing path for this acquisition

    if cicada == 1
        if strcmp(temporal_cleanup_mode, 'matched') && ...
                temporal_transform_requested

            processing_path = 'matched_temporal_ica';

        elseif strcmp(temporal_cleanup_mode, 'legacy_sequential')

            processing_path = 'legacy_sequential';

        else

            processing_path = 'subject_ica_reused_no_temporal_transform';

        end
    else
        processing_path = 'non_cicada_standard';
    end

    % Record the actual IC selection file, when applicable.
    if contains(test_cleaned_file_info.name, '_CICADA_')
        selection_source = IC_selection_file;
    else
        selection_source = '';
    end


    %% Spatial-processing provenance

    % Matched cleanup uses original BOLD geometry.
    % Other paths use the subject-level cleaned BOLD geometry.
    if strcmp(processing_path, 'matched_temporal_ica')
        spatial_source = fullfile( ...
            orig_file_info.folder, orig_file_info.name);
    else
        spatial_source = fullfile( ...
            cleaned_file_info.folder, cleaned_file_info.name);
    end

    spatial_header = niftiinfo(spatial_source);
    voxel_sizes_mm = spatial_header.PixelDimensions(1:3);

    [sigma_vox, sigma_mm, ~] = ...
        cicada_fwhm_mm_to_sigma_vox( ...
            smoothing_kernel, voxel_sizes_mm);

    spatial_info = struct( ...
        'SourceGeometryFile', spatial_source, ...
        'VoxelSizesMM', voxel_sizes_mm, ...
        'GaussianFWHMmm', smoothing_kernel, ...
        'GaussianSigmaMM', sigma_mm, ...
        'GaussianSigmaVoxels', sigma_vox, ...
        'FunctionalMaskApplied', true, ...
        'MaskNormalizedSmoothing', smoothing_kernel ~= 0, ...
        'SmoothingImplementation', 'MATLAB imgaussfilt3');

    if ~isempty(producer_ticket)
        actual_spatial = spatial_info;
        actual_spatial.VoxelwiseScalingEnabled = logical(voxelwise_scale_flag);
        producer_recipe_file = cicada_group_producer_recipe_v01( ...
            'finish', producer_ticket, cleaned_file, ...
            cleaned_temporal_info, actual_spatial);
    end

    % Index m corresponds to successfully processed QC acquisitions.
    Group_QC.Provenance.Runs(m) = struct( ...
        'Subject', sub_id, ...
        'Session', ses_id, ...
        'Task', task_name, ...
        'SubjectLevelCleanedBOLD', fullfile( ...
            cleaned_file_info.folder, cleaned_file_info.name), ...
        'OriginalComparisonBOLD', fullfile( ...
            orig_file_info.folder, orig_file_info.name), ...
        'GroupPreparedCleanedBOLD', cleaned_file, ...
        'ProducerRecipeFile', producer_recipe_file, ...
        'PreparationReusedFromCache', logical(preparation_cache_hit), ...
        'PreparationCacheSourceGroup', preparation_cache_source, ...
        'PreparationCacheReceipt', preparation_cache_receipt, ...
        'PreparationCacheMissReason', preparation_cache_miss_reason, ...
        'ReferenceCacheDirectory', reference_cache_dir, ...
        'ComparisonReferenceReused', logical(compare_ref_hit), ...
        'OriginalReferenceReused', logical(orig_ref_hit), ...
        'ComparisonReferenceStatus', compare_ref_status, ...
        'OriginalReferenceStatus', orig_ref_status, ...
        'QCReusedFromCache', false, ...
        'QCCacheStatus', '', ...
        'QCSamplingTruncated', false, ...
        'QCCacheParentSHA256', '', ...
        'ICSelectionFile', selection_source, ...
        'EffectiveProcessingPath', processing_path, ...
        'TemporalTransformRequested', ...
            logical(temporal_transform_requested), ...
        'TemporalProcessing', cleaned_temporal_info, ...
        'SpatialProcessing', spatial_info);

    % OK, now FINALLY loop through cleaned_dir files, and run qc for all of them!
    % then finally individually grab relevant qc
    fprintf('Now calculating/verifying per-scan QC\n')
    qc_cache_hit = false;
    qc_cache_reason = 'QC cache not requested';
    qc_parent_hash = "";
    qc_sample_truncated = false;
    qc_cfg = struct();
    if write_qc_checkpoints
        if contains(cleaned_file_info.name,'manual','IgnoreCase',true)
            qc_cicada_type = 'manual';
        elseif cicada == 1
            qc_cicada_type = 'auto';
        else
            qc_cicada_type = '';
        end
        if cicada == 1
            qc_ic_file = IC_selection_file;
        else
            qc_ic_file = '';
        end
        qc_deps_cfg = struct('TaskDir',task_dir,'CleanedFile',cleaned_file, ...
            'CompareFile',compare_file,'OriginalFile',orig_file, ...
            'CICADAType',qc_cicada_type,'SelectedICFile',qc_ic_file, ...
            'Demographics',curr_demographics,'SamplingRequested',samps);
        qc_cfg.ScanKey = sprintf('sub-%s_ses-%s_task-%s',sub_id,ses_id,task_name);
        qc_cfg.AllowRelocatedDependencies=allow_relocated_scan_qc_cache;
        qc_cfg.Dependencies = cicada_group_scan_qc_dependencies(qc_deps_cfg);
        if ~isempty(preparation_cache_source)
            qc_cfg.GroupDir = preparation_cache_source;
            qc_cfg.RequireArchivedCheckpoint = source_requires_archive;
            hit = cicada_group_scan_qc_cache_v01('lookup',qc_cfg);
            qc_cache_hit = hit.Hit;
            qc_cache_reason = hit.Reason;
            if qc_cache_hit
                qc_parent_hash = hit.SourceRecordSHA256;
                qc_cfg.ExpectedSnapshot = hit.VerifiedDependencies;
                qc_sample_truncated = hit.SamplingTruncated;
                cleaned_data = cleaned_file;
                data_mask = char(string(hit.Products.DataMask));
                data_signal_mask = char(string(hit.Products.DataSignalMask));
                signalandnoise_overlap = char(string(hit.Products.SignalNoiseOverlap));
                support_products = hit.Products.SupportProducts;
                cleaned_qc_photo_paths = {};
                cleaned_qc_table = hit.Tables.group_qc_table;
                compare_qc_table = hit.Tables.group_compare_qc_table;
                orig_qc_table = hit.Tables.group_orig_qc_table;
                cleaned_qc_corrs_table = hit.Tables.group_qc_corrs_table;
                compare_qc_corrs_table = hit.Tables.group_compare_qc_corrs_table;
                orig_qc_corrs_table = hit.Tables.group_orig_qc_corrs_table;
            end
        end
    end
    if ~qc_cache_hit
        [cleaned_data, data_mask, data_signal_mask, signalandnoise_overlap, cleaned_qc_table, ...
            cleaned_qc_corrs_table, cleaned_qc_photo_paths, ...
            compare_qc_table, compare_qc_corrs_table, ...
            orig_qc_table, orig_qc_corrs_table, support_products] = ...
            cicada_get_qc(cleaned_dir, cleaned_file, compare_file, orig_file, ...
                          samps, curr_demographics);
    end
    Group_QC.Provenance.Runs(m).QCReusedFromCache = logical(qc_cache_hit);
    Group_QC.Provenance.Runs(m).QCCacheStatus = qc_cache_reason;
    Group_QC.Provenance.Runs(m).QCSamplingTruncated = logical(qc_sample_truncated);
    Group_QC.Provenance.Runs(m).QCCacheParentSHA256 = char(qc_parent_hash);

    if preparation_cache_hit
        prep_status = 'reused';
    else
        prep_status = 'computed';
    end
    if qc_cache_hit
        qc_status = 'reused';
    elseif write_qc_checkpoints
        qc_status = 'computed';
    else
        qc_status = 'computed_no_cache';
    end
    fprintf('  Group cache: preparation %s | per-scan QC %s\n', ...
        prep_status,qc_status);
    if cache_events_enabled
        [cache_fid,cache_msg] = fopen(cache_events_file,'a');
        if cache_fid>=0
            key = sprintf('sub-%s_ses-%s_task-%s',sub_id,ses_id,task_name);
            prep_detail = regexprep(char(string(preparation_cache_miss_reason)), ...
                '[\t\r\n]',' ');
            qc_detail = regexprep(char(string(qc_cache_reason)), ...
                '[\t\r\n]',' ');
            row_count=fprintf(cache_fid,'%s\t%s\t%s\t%s\t%s\n', ...
                key,prep_status,prep_detail,qc_status,qc_detail);
            close_status=fclose(cache_fid);
            cache_events_enabled=(row_count>0 && close_status==0);
            if ~cache_events_enabled
                cache_msg='TSV append or close failed';
            end
        else
            cache_events_enabled=false;
        end
        if ~cache_events_enabled
            warning('CICADA:OptionalCacheAuditUnavailable', ...
                ['Optional Group cache-events TSV write failed (%s). ', ...
                 'Continuing; cache decisions remain in Group QC provenance.'], ...
                cache_msg);
        end
    end

    if write_qc_checkpoints
        % Rebuild the cache under THIS output directory, including on hits,
        % so this Group run can be the source of another review iteration.
        qc_cfg.Dependencies = cicada_group_scan_qc_dependencies(qc_deps_cfg);
        qc_cfg.GroupDir = output_dir;
        qc_cfg.ParentRecordSHA256 = qc_parent_hash;
        qc_cfg.Tables = struct('group_qc_table',cleaned_qc_table, ...
            'group_compare_qc_table',compare_qc_table, ...
            'group_orig_qc_table',orig_qc_table, ...
            'group_qc_corrs_table',cleaned_qc_corrs_table, ...
            'group_compare_qc_corrs_table',compare_qc_corrs_table, ...
            'group_orig_qc_corrs_table',orig_qc_corrs_table);
        qc_cfg.Products = struct('DataMask',data_mask, ...
            'DataSignalMask',data_signal_mask, ...
            'SignalNoiseOverlap',signalandnoise_overlap, ...
            'SupportProducts',support_products);
        cicada_group_scan_qc_cache_v01('save',qc_cfg);
    end

    % make and get tstd
    % Also calculate and grab a tstd and grab per region
    naming_id = ['sub-', sub_id, '_ses-', ses_id, '_task-', task_name];
    call_fsl(['fslmaths ', cleaned_file, ' -Tstd -mul ', funcmask, ' ', output_dir, '/', naming_id, '_tstd.nii.gz']);
    tstd = [output_dir, '/', naming_id, '_tstd.nii.gz']; % standard deviation in time of subject. Can be helpful to look at

    % now, to save space, we should delete the orig and compare data from
    % data dir
    if isfile(compare_file)
        delete(compare_file)
    end

    if isfile(orig_file)
        delete(orig_file)
    end

    % then we need to be adding this information into the group qc stuff
    % (Group_QC struct)
    cleaned_data_list{m} = cleaned_data;
    data_mask_list{m} = data_mask;
    data_signal_mask_list{m} = data_signal_mask;
    signalandnoise_overlap_list{m} = signalandnoise_overlap;
    tstd_list{m} = tstd;
    support_products_list{m} = support_products;
    task_event_file_exist_list{m} = ~isempty(task_event_file);
    poorly_improved_list{m} = logical(poorly_improved);
    improvement_screen_failed_list{m} = logical(improvement_screen_failed);


    % QC info!
    % And then move the qc photos to their respective folders & grab all qc
    % values (sampled). plot AFTER. 8p comparison is always a good base
    % comparison.
    compare_image_info = dir([task_dir, '/qc/sub*ses*task*', file_tag, '*vs*' compare_tag, '*qc_plots.jpg']); % specific to file tag of interest to 8p only
    compare_data_info = dir([task_dir, '/qc/sub*ses*task*', file_tag, '*vs*', compare_tag, '*qc_vals.mat']); % specific to file tag of interest to 8p only
    if ~isempty(compare_image_info)
        curr_compare_image_file = [compare_image_info.folder, '/', compare_image_info.name];
        comparison_tag = extractBetween(compare_image_info.name, [task_name, '_'], '_qc_plots.jpg');
        comparison_tag = comparison_tag{:};
        photo_fol = [output_dir, '/qc_photos_', comparison_tag];
        copyfile(curr_compare_image_file, photo_fol)
    end

    % now is a good time to grab network identifiability too!
    network_identifiability_file = [task_dir, '/qc/network_identifiability.nii.gz'];
    if cicada == 1 && isfile(network_identifiability_file)
        fprintf('Copying network identifiability image information:\n')
        curr_network_identifiability = niftiread(network_identifiability_file);
        curr_denoised_network_identifiability = curr_network_identifiability(:,:,:,1);
        curr_compare_network_identifiability = curr_network_identifiability(:,:,:,2);
        curr_orig_network_identifiability = curr_network_identifiability(:,:,:,3);

        % save organized data. Will need to write to nifti once complete
        denoised_network_identifiability(:,:,:,m) = curr_denoised_network_identifiability;
        compare_network_identifiability(:,:,:,m) = curr_compare_network_identifiability;
        orig_network_identifiability(:,:,:,m) = curr_orig_network_identifiability;
    else
        fprintf('No network identifiability image found!\n')
    end

    % Now, add all corrs into the group (compare is already done above in for loop)!
    if m == 1
         % if it is first instance, then group qc table is just subject qc
         % table
         group_qc_table = cleaned_qc_table;
         group_qc_corrs_table = cleaned_qc_corrs_table;
         if orig_only == 0
             group_compare_qc_table = compare_qc_table;
             group_orig_qc_table = orig_qc_table;

             group_orig_qc_corrs_table = orig_qc_corrs_table;
             group_compare_qc_corrs_table = compare_qc_corrs_table;
         end
    else
        % otherwise, tack it on to the end
        group_qc_table = [group_qc_table; cleaned_qc_table];
        group_qc_corrs_table = [group_qc_corrs_table; cleaned_qc_corrs_table];
        if orig_only == 0
            group_orig_qc_table = [group_orig_qc_table; orig_qc_table];
            group_compare_qc_table = [group_compare_qc_table; compare_qc_table];

            group_orig_qc_corrs_table = [group_orig_qc_corrs_table; orig_qc_corrs_table];
            group_compare_qc_corrs_table = [group_compare_qc_corrs_table; compare_qc_corrs_table];
        end
    end

    m = m+1; % increment successful counter
end
fprintf('\nFinished scan processing. Rebuilding cohort-relative Group QC.\n')
if isfield(Group_QC.Provenance,'Runs') && ~isempty(Group_QC.Provenance.Runs)
    runrecords = Group_QC.Provenance.Runs;
    n_scans = numel(runrecords);
    n_prep_hits = sum([runrecords.PreparationReusedFromCache]);
    n_qc_hits = sum([runrecords.QCReusedFromCache]);
    fprintf('Group cache summary: preparation %d/%d reused; QC %d/%d reused.\n', ...
        n_prep_hits,n_scans,n_qc_hits,n_scans);
    if cache_events_enabled
        fprintf('  Cache details: %s\n',cache_events_file);
    else
        fprintf('  Cache details: saved in Group QC provenance (TSV unavailable).\n');
    end
end



% record the bad data that was not even looked at, for easy reference later:
Group_QC.bad_data_prefixes = bad_data_prefixes;

% go to general group folder for this specific set
cd(output_dir)
output_dir = pwd; % hard code it is the full thing

% Calculate outliers based on the final qc table. Do it in three ways and
% add it to the qc table (only if this is CICADA though!):
final_qc_table = group_qc_table;
final_qc_corrs_table = group_qc_corrs_table;

% Now we can calculate outliers, but some are only calculated in this
% manner IF it is CICADA data
if cicada == 1
    % Cohort outlier diagnostics and selected CICADA exclusions.
    % Preserve legacy fields and numerical definitions for parity.
    [outlierFlags, boldfreq_highfreq] = cicada_group_classify_outliers( ...
        final_qc_table, task_event_file_exist_list, ...
        poorly_improved_list, improvement_screen_failed_list);
    final_qc_table.boldfreq_highfreq_ratio = boldfreq_highfreq;
    Group_QC.boldfreq_highfreq_ratio = boldfreq_highfreq;
    outlierNames = fieldnames(outlierFlags);
    for iiFlag = 1:numel(outlierNames)
        Group_QC.(outlierNames{iiFlag}) = outlierFlags.(outlierNames{iiFlag});
    end
    cicada_outliers = Group_QC.cicada_outliers;

    % record into data notes:
    for ico = 1:length(cicada_outliers)

        if cicada_outliers(ico)

            % Outlier indices correspond to rows of final_qc_table, not
            % necessarily the original input arrays because runs may have
            % been skipped before reaching Group QC.
            outlier_subject = ...
                char(string(final_qc_table.subject(ico)));

            outlier_session = ...
                char(string(final_qc_table.session(ico)));

            outlier_task = ...
                char(string(final_qc_table.task(ico)));

            data_notes{data_notes_iter, :} = { ...
                outlier_subject, ...
                outlier_session, ...
                outlier_task, ...
                'CICADA Outlier', ...
                ['Group CICADA automatically labeled this as an outlier ' ...
                 'compared to the other data.']};

            data_notes_iter = data_notes_iter + 1;

            fprintf([ ...
                '%s %s %s: Group CICADA automatically labeled this as ' ...
                'an outlier compared to the other data and removed it ' ...
                'from group analyses.\n'], ...
                outlier_subject, outlier_session, outlier_task);

        end

    end

    % add to final qc table
    final_qc_table.low_number_total_ics = Group_QC.low_number_total_ics;
    final_qc_table.low_ics_labeled_signal = Group_QC.low_ics_labeled_signal; % this should give similar to low fraction signal variance kept, but this insures anything with only 2 ICs kept are excluded
    final_qc_table.low_fraction_signal_variance_kept = Group_QC.low_fraction_signal_variance_kept;
    final_qc_table.low_GM = Group_QC.low_GM; % maybe do not need if we have gm coverage by signal and signal overlap with gm
    final_qc_table.low_Smoothing = Group_QC.low_Smoothing;
    final_qc_table.low_power_overlap = Group_QC.low_power_overlap;
    % Preserve the spectral criterion in the portable CSV too (historically
    % only recorded in group_qc.mat; review-queue reasons could omit it).
    final_qc_table.low_boldfreq_highfreq_ratio = ...
        Group_QC.low_boldfreq_highfreq_ratio;
    final_qc_table.low_gm_jaccard = Group_QC.low_gm_jaccard;
    final_qc_table.low_gm_coverage_by_signal = Group_QC.low_gm_coverage_by_signal;
    final_qc_table.low_signal_overlap_with_gm = Group_QC.low_signal_overlap_with_gm;
    final_qc_table.low_GM_NotGM_mean_var_prop = Group_QC.low_GM_NotGM_mean_var_prop;
    final_qc_table.high_DVARS_corr = Group_QC.high_DVARS_corr;
    final_qc_table.high_FD_corr = Group_QC.high_FD_corr;
    final_qc_table.high_retained_motion = Group_QC.high_retained_motion;
    final_qc_table.cicada_outliers = Group_QC.cicada_outliers;   
    final_qc_table.poorly_improved = Group_QC.poorly_improved;
    final_qc_table.improvement_screen_failed = Group_QC.improvement_screen_failed;
    % Human-readable reasons are a descriptive export of the EXISTING seven
    % flags; do not alter any CICADA outlier or image_keep decision.
    reasonFields = {'high_retained_motion','low_gm_jaccard', ...
        'low_GM_NotGM_mean_var_prop','low_power_overlap', ...
        'low_boldfreq_highfreq_ratio','low_ics_labeled_signal', ...
        'improvement_screen_failed'};
    reasonText = repmat("",height(final_qc_table),1);
    for ir = 1:numel(reasonFields)
        flagName = reasonFields{ir};
        flagValues = Group_QC.(flagName);
        hit = logical(flagValues(:));
        for row = find(hit).'
            if strlength(reasonText(row)) > 0
                reasonText(row) = reasonText(row) + " | ";
            end
            reasonText(row) = reasonText(row) + string(flagName);
        end
    end
    final_qc_table.outlier_reasons = reasonText;
end

% Now, get liberal outliers (not restrictive)
Group_QC.liberal_outliers = final_qc_table.mean_FD > 0.55;

% Finally, conservative outliers: median FD
Group_QC.conservative_outliers = (final_qc_table.mean_FD > 0.25) | ...
    (final_qc_table.Percent_FD_gt_point2mm > 20) | ...
    (final_qc_table.AnyFD_gt_5mm);

% sort data_notes
data_notes_sorted = sortrows(data_notes, 'Subject', 'ascend');
% save data notes, and write it as a table!
Group_QC.data_notes = data_notes_sorted;
writetable(data_notes_sorted, 'group_qc_data_notes_table.csv')

% Make a final list of what images (out of the ones kept in group_qc_data)
% are used for future analyses
% remove outliers from the rest of analysis
if cicada == 1
    % CICADA outliers are the outliers determined by this script. 
    image_keep = ~Group_QC.cicada_outliers;
else
    image_keep = true(size(Group_QC.liberal_outliers)); % keep everyone if you do not have cicada outliers
end

% save image_keep so it is easy in the future to know what images were left
% out of MELODIC Group IC
Group_QC.Images_Used = image_keep;


%% Record final Group ICA input selections

% Each provenance run must correspond to one successful QC run.
n_processed = numel(image_keep);

assert(n_processed == numel(Group_QC.Provenance.Runs) && ...
       n_processed == numel(cleaned_data_list) && ...
       n_processed == height(final_qc_table), ...
    'Group ICA selections do not align with provenance/QC runs.');

% Record selection without assuming MELODIC was rerun.
for k = 1:n_processed
    Group_QC.Provenance.Runs(k).SelectedForGroupICA = ...
        logical(image_keep(k));
end

% Summary of selection and exclusion decisions.
Group_QC.Provenance.GroupSelection = struct( ...
    'ProcessedRunCount', n_processed, ...
    'SelectedRunCount', sum(image_keep), ...
    'ExcludedAfterQCCount', sum(~image_keep), ...
    'UserPreexcludedRunIDs', {bad_data_prefixes});


% add to final qc table
final_qc_table.liberal_outliers = Group_QC.liberal_outliers;
final_qc_table.conservative_outliers = Group_QC.conservative_outliers;
final_qc_table.image_keep = Group_QC.Images_Used; % All images except cicada_outliers

% Optional BIDS metadata enrichment
% Automatically detect the BIDS root from derivatives/cicada.
% Does not affect imaging, QC metrics, or outlier decisions.

if ~exist('bids_root','var') || isempty(bids_root)
    bids_root = fileparts(fileparts(cicada_home));
end
if isstring(bids_root) && isscalar(bids_root)
    bids_root = char(bids_root);
end


if ~isempty(bids_root) && isfile(fullfile(bids_root, 'dataset_description.json'))

    [final_qc_table, bids_metadata_audit] = ...
        cicada_group_bids_metadata(final_qc_table, bids_root);

    Group_QC.Provenance.BIDSMetadata = bids_metadata_audit;

    fprintf('\nBIDS metadata enrichment:\n');
    fprintf('  Participant matches: %d\n', ...
        bids_metadata_audit.ParticipantMatches);
    fprintf('  Session matches: %d\n', ...
        bids_metadata_audit.SessionMatches);
    fprintf('  Scan matches: %d\n', ...
        bids_metadata_audit.ScanMatches);
end

writetable(final_qc_table, 'group_qc_table.csv') % can use this and sort by gm_signal and signal_gm proportions and also number_kept_ics to help find the bad or adjustable data
writetable(final_qc_corrs_table, 'group_qc_corrs_table.csv') % does have subject, session, and task recorded as column variables too!
Group_QC.final_qc_table = final_qc_table;
Group_QC.final_qc_corrs_table = final_qc_corrs_table;
if orig_only == 0
    % there is only a compare and orig qc corrs table if we are not just
    % looking at the original data only
    Group_QC.compare_qc_table = group_compare_qc_table;
    Group_QC.orig_qc_table = group_orig_qc_table;

    Group_QC.compare_qc_corrs_table = group_compare_qc_corrs_table;
    Group_QC.orig_qc_corrs_table = group_orig_qc_corrs_table;
else
    group_compare_qc_table = table();
    group_orig_qc_table = table();

    group_compare_qc_corrs_table = table();
    group_orig_qc_corrs_table = table();

    Group_QC.compare_qc_table = group_compare_qc_table;
    Group_QC.orig_qc_table = group_orig_qc_table;

    Group_QC.compare_qc_corrs_table = group_compare_qc_corrs_table;
    Group_QC.orig_qc_corrs_table = group_orig_qc_corrs_table;
end

% also make a qc_corrs table that is without the cicada outliers!

% Step 1: Identify bad subject-session-task combinations
cicada_outlier_combos = group_qc_table(image_keep == 0, {'subject', 'session', 'task'}); % Marked by CICADA as a "cicada_outlier" 

% Step 2: Start with full table, then remove bad rows
group_qc_corrs_cicada_outliers_removed_table = group_qc_corrs_table;
group_compare_qc_corrs_cicada_outliers_removed_table = group_compare_qc_corrs_table;
group_orig_qc_corrs_cicada_outliers_removed_table = group_orig_qc_corrs_table;

% Step 3: Loop through each bad combination and remove matches
for i = 1:height(cicada_outlier_combos)
    is_bad_cicada_cleaned = strcmp(group_qc_corrs_cicada_outliers_removed_table.subject, cicada_outlier_combos.subject{i}) & ...
             strcmp(group_qc_corrs_cicada_outliers_removed_table.session, cicada_outlier_combos.session{i}) & ...
             strcmp(group_qc_corrs_cicada_outliers_removed_table.task, cicada_outlier_combos.task{i});

    is_bad_cicada_compare = strcmp(group_compare_qc_corrs_cicada_outliers_removed_table.subject, cicada_outlier_combos.subject{i}) & ...
             strcmp(group_compare_qc_corrs_cicada_outliers_removed_table.session, cicada_outlier_combos.session{i}) & ...
             strcmp(group_compare_qc_corrs_cicada_outliers_removed_table.task, cicada_outlier_combos.task{i});

    is_bad_cicada_orig = strcmp(group_orig_qc_corrs_cicada_outliers_removed_table.subject, cicada_outlier_combos.subject{i}) & ...
             strcmp(group_orig_qc_corrs_cicada_outliers_removed_table.session, cicada_outlier_combos.session{i}) & ...
             strcmp(group_orig_qc_corrs_cicada_outliers_removed_table.task, cicada_outlier_combos.task{i});

    group_qc_corrs_cicada_outliers_removed_table(is_bad_cicada_cleaned, :) = [];  % remove matching rows
    group_compare_qc_corrs_cicada_outliers_removed_table(is_bad_cicada_compare, :) = [];  % remove matching rows
    group_orig_qc_corrs_cicada_outliers_removed_table(is_bad_cicada_orig, :) = [];  % remove matching rows

end


% Save qc corrs data for quick and easy comparison plotting
save('qc_corrs_data.mat', 'group_qc_corrs_table', 'group_compare_qc_corrs_table', 'group_orig_qc_corrs_table', ...
    'group_qc_corrs_cicada_outliers_removed_table', 'group_compare_qc_corrs_cicada_outliers_removed_table', 'group_orig_qc_corrs_cicada_outliers_removed_table')
save('qc_data.mat', 'group_qc_table', 'group_compare_qc_table', 'group_orig_qc_table')

% Optional archival checkpoint export AFTER the two source MAT files are
% complete, BEFORE plotting or expensive Group ICA. Bundle destination is a
% sibling of the Group run, so source and checkpoint cannot be confused.
% The helper publishes atomically and refuses overwrites. Its verification
% is a lossless QC-table round-trip, NOT validation of QC-cache eligibility.
if write_qc_checkpoints
    checkpoint_bundle_dir = [output_dir, '_per_scan_qc_checkpoints'];
    cicada_group_qc_checkpoint_bundle('create', output_dir, checkpoint_bundle_dir);
    checkpoint_check = cicada_group_qc_checkpoint_bundle( ...
        'verify', output_dir, checkpoint_bundle_dir);
    assert(checkpoint_check.QCScans == height(group_qc_table) && ...
        checkpoint_check.TableCount == 6, ...
        'CICADA:GroupQCCheckpointVerification', ...
        'Group per-scan checkpoint round-trip verification failed.');
    Group_QC.Provenance.PerScanQCCheckpoints = struct( ...
        'BundleDirectory', checkpoint_bundle_dir, ...
        'SourceMATFilesVerified', true, ...
        'ScanCount', checkpoint_check.QCScans, ...
        'RawTableCount', checkpoint_check.TableCount, ...
        'ProcessingReuseAuthorized', false, ...
        'PerScanContentVerifiedReuseAvailable',true);
    fprintf('  Per-scan QC checkpoints verified: %d scans, %d tables.\n', ...
        checkpoint_check.QCScans,checkpoint_check.TableCount);
end

% Now do group plotting, first with all data
dcorrt = group_qc_corrs_table; % same as final qc corrs table
ocorrt = group_orig_qc_corrs_table;

dcorrt_cor = group_qc_corrs_cicada_outliers_removed_table; % cicada outliers removed
ocorrt_cor = group_orig_qc_corrs_cicada_outliers_removed_table;


% Plotting depends on the existence of comparison tables
% Don't plot if it is just original data
% see if we have compare data to deal with here
if ~isempty(group_compare_qc_corrs_table)

    ccorrt = group_compare_qc_corrs_table;
    ccorrt_cor = group_compare_qc_corrs_cicada_outliers_removed_table; % cicada_outliers removed


    % Set appropriate titles and destination
    title_string = ...
    ['Group_QC_', cleaned_file_tag, '_vs_', compare_tag];
    qc_plots_dest = [output_dir, '/', title_string, '_plots.jpg'];

    % now we can plot everyone
    plot_qc(cell2mat(dcorrt.Edge_Edge_Corr), cell2mat(dcorrt.FD_GM_Corr), ...
        cell2mat(dcorrt.DVARS_GM_Corr), cell2mat(dcorrt.Outbrain_Outbrain_Corr), ...
        cell2mat(dcorrt.WMCSF_WMCSF_Corr), cell2mat(dcorrt.CSF_CSF_Corr), ...
        cell2mat(dcorrt.NotGM_NotGM_Corr), cell2mat(dcorrt.GM_GM_Corr), ...
        cell2mat(dcorrt.Suscept_Suscept_Corr), cell2mat(ccorrt.Edge_Edge_Corr), ...
        cell2mat(ccorrt.FD_GM_Corr), cell2mat(ccorrt.DVARS_GM_Corr), ...
        cell2mat(ccorrt.Outbrain_Outbrain_Corr), cell2mat(ccorrt.WMCSF_WMCSF_Corr), ...
        cell2mat(ccorrt.CSF_CSF_Corr), cell2mat(ccorrt.NotGM_NotGM_Corr), ...
        cell2mat(ccorrt.GM_GM_Corr), cell2mat(ccorrt.Suscept_Suscept_Corr), ...
        cell2mat(ocorrt.Edge_Edge_Corr), cell2mat(ocorrt.FD_GM_Corr), ...
        cell2mat(ocorrt.DVARS_GM_Corr), cell2mat(ocorrt.Outbrain_Outbrain_Corr), ...
        cell2mat(ocorrt.WMCSF_WMCSF_Corr), cell2mat(ocorrt.CSF_CSF_Corr), ...
        cell2mat(ocorrt.NotGM_NotGM_Corr), cell2mat(ocorrt.GM_GM_Corr), ...
        cell2mat(ocorrt.Suscept_Suscept_Corr), ...
        [], [], [], title_string, qc_plots_dest, cleaned_file_tag)


    % Set appropriate titles and destination
    title_string_cor = ...
    ['Group_QC_', cleaned_file_tag, ...
     '_vs_', compare_tag, '_cicada_outliers_removed'];
    qc_plots_dest_cor = [output_dir, '/', title_string_cor, '_plots.jpg'];

    % now we can plot with cicada_outliers removed for comparison
    plot_qc(cell2mat(dcorrt_cor.Edge_Edge_Corr), cell2mat(dcorrt_cor.FD_GM_Corr), ...
        cell2mat(dcorrt_cor.DVARS_GM_Corr), cell2mat(dcorrt_cor.Outbrain_Outbrain_Corr), ...
        cell2mat(dcorrt_cor.WMCSF_WMCSF_Corr), cell2mat(dcorrt_cor.CSF_CSF_Corr), ...
        cell2mat(dcorrt_cor.NotGM_NotGM_Corr), cell2mat(dcorrt_cor.GM_GM_Corr), ...
        cell2mat(dcorrt_cor.Suscept_Suscept_Corr), cell2mat(ccorrt_cor.Edge_Edge_Corr), ...
        cell2mat(ccorrt_cor.FD_GM_Corr), cell2mat(ccorrt_cor.DVARS_GM_Corr), ...
        cell2mat(ccorrt_cor.Outbrain_Outbrain_Corr), cell2mat(ccorrt_cor.WMCSF_WMCSF_Corr), ...
        cell2mat(ccorrt_cor.CSF_CSF_Corr), cell2mat(ccorrt_cor.NotGM_NotGM_Corr), ...
        cell2mat(ccorrt_cor.GM_GM_Corr), cell2mat(ccorrt_cor.Suscept_Suscept_Corr), ...
        cell2mat(ocorrt_cor.Edge_Edge_Corr), cell2mat(ocorrt_cor.FD_GM_Corr), ...
        cell2mat(ocorrt_cor.DVARS_GM_Corr), cell2mat(ocorrt_cor.Outbrain_Outbrain_Corr), ...
        cell2mat(ocorrt_cor.WMCSF_WMCSF_Corr), cell2mat(ocorrt_cor.CSF_CSF_Corr), ...
        cell2mat(ocorrt_cor.NotGM_NotGM_Corr), cell2mat(ocorrt_cor.GM_GM_Corr), ...
        cell2mat(ocorrt_cor.Suscept_Suscept_Corr), ...
        [], [], [], title_string_cor, qc_plots_dest_cor, cleaned_file_tag)

elseif ~isempty(group_orig_qc_corrs_table)

    % we can plot now! There is no compare data
    title_string = ['Group_QC_' cleaned_file_tag, '_vs_orig'];
    qc_plots_dest = [output_dir, '/', title_string, '_plots.jpg'];


    plot_qc(cell2mat(dcorrt.Edge_Edge_Corr), cell2mat(dcorrt.FD_GM_Corr), ...
        cell2mat(dcorrt.DVARS_GM_Corr), cell2mat(dcorrt.Outbrain_Outbrain_Corr), ...
            cell2mat(dcorrt.WMCSF_WMCSF_Corr), cell2mat(dcorrt.CSF_CSF_Corr), ...
            cell2mat(dcorrt.NotGM_NotGM_Corr), cell2mat(dcorrt.GM_GM_Corr), ...
            cell2mat(dcorrt.Suscept_Suscept_Corr), ...
            [], [], [], [], [], [], [], [], [], ...
            cell2mat(ocorrt.Edge_Edge_Corr), cell2mat(ocorrt.FD_GM_Corr), ...
            cell2mat(ocorrt.DVARS_GM_Corr), cell2mat(ocorrt.Outbrain_Outbrain_Corr), ...
            cell2mat(ocorrt.WMCSF_WMCSF_Corr), cell2mat(ocorrt.CSF_CSF_Corr), ...
            cell2mat(ocorrt.NotGM_NotGM_Corr), cell2mat(ocorrt.GM_GM_Corr), ...
            cell2mat(ocorrt.Suscept_Suscept_Corr), ...
            [], [], [], title_string, qc_plots_dest, cleaned_file_tag)

    % Set appropriate titles and destination
    title_string_cor = ['Group_QC_', cleaned_file_tag, '_vs_orig_cicada_outliers_removed'];
    qc_plots_dest_cor = [output_dir, '/', title_string_cor, '_plots.jpg'];

    % now we can plot with cicada_outliers removed for comparison
    plot_qc(cell2mat(dcorrt_cor.Edge_Edge_Corr), cell2mat(dcorrt_cor.FD_GM_Corr), ...
        cell2mat(dcorrt_cor.DVARS_GM_Corr), cell2mat(dcorrt_cor.Outbrain_Outbrain_Corr), ...
        cell2mat(dcorrt_cor.WMCSF_WMCSF_Corr), cell2mat(dcorrt_cor.CSF_CSF_Corr), ...
        cell2mat(dcorrt_cor.NotGM_NotGM_Corr), cell2mat(dcorrt_cor.GM_GM_Corr), ...
        cell2mat(dcorrt_cor.Suscept_Suscept_Corr), ...
        [], [], [], [], [], [], [], [], [], ...
        cell2mat(ocorrt_cor.Edge_Edge_Corr), cell2mat(ocorrt_cor.FD_GM_Corr), ...
        cell2mat(ocorrt_cor.DVARS_GM_Corr), cell2mat(ocorrt_cor.Outbrain_Outbrain_Corr), ...
        cell2mat(ocorrt_cor.WMCSF_WMCSF_Corr), cell2mat(ocorrt_cor.CSF_CSF_Corr), ...
        cell2mat(ocorrt_cor.NotGM_NotGM_Corr), cell2mat(ocorrt_cor.GM_GM_Corr), ...
        cell2mat(ocorrt_cor.Suscept_Suscept_Corr), ...
        [], [], [], title_string_cor, qc_plots_dest_cor, cleaned_file_tag)
end

fprintf('Finished Group QC Plotting!\n')

% Now write network identifiability nifti files!
if cicada == 1 && isfile(network_identifiability_file)
    network_identifiability_info = niftiinfo(network_identifiability_file);
    network_identifiability_info.ImageSize = [network_identifiability_info.ImageSize(1:3), (m-1)];
    network_identifiability_info.Datatype = 'single';

    % denoised
    network_identifiability_info.Filename = [output_dir, '/network_identifiability_', cleaned_file_tag, '.nii.gz'];
    niftiwrite(single(denoised_network_identifiability), network_identifiability_info.Filename, network_identifiability_info, 'Compressed', true);

    % compare
    %compare_file_tag = extractAfter(compare_tag, '_vs_');
    network_identifiability_info.Filename = [output_dir, '/network_identifiability_', compare_tag, '.nii.gz'];
    niftiwrite(single(compare_network_identifiability), network_identifiability_info.Filename, network_identifiability_info, 'Compressed', true);

    % orig
    network_identifiability_info.Filename = [output_dir, '/network_identifiability_orig.nii.gz'];
    niftiwrite(single(orig_network_identifiability), network_identifiability_info.Filename, network_identifiability_info, 'Compressed', true);
end


% Now work on the images (we already have image_keep set from earlier)

% Merge Group products with checked FSL return codes AND readable NIfTI
% postconditions. This is especially important in QC-only mode: no saved
% Group QC/ICA manifest should attest to incomplete image products.
keptCount = nnz(image_keep);
if cicada == 1
    overlapOut = fullfile(output_dir,'signal_noise_overlaps.nii.gz');
    [status, msg] = call_fsl(['fslmerge -a "', overlapOut, '" ', ...
        strjoin(strcat('"',signalandnoise_overlap_list(image_keep),'"'))]);
    cicada_group_assert_fsl_nifti_v10(status,msg,overlapOut,keptCount, ...
        'signal/noise overlap stack');
end

% Preserve the original per-scan temporal SD files until BOTH merging and
% in-place normalization are confirmed successful.
tstdOut = fullfile(output_dir,'temporal_standard_deviations.nii.gz');
[status, msg] = call_fsl(['fslmerge -a "', tstdOut, '" ', ...
    strjoin(strcat('"',tstd_list(image_keep),'"'))]);
cicada_group_assert_fsl_nifti_v10(status,msg,tstdOut,keptCount, ...
    'temporal SD stack');
[status, msg] = call_fsl(['fslmaths "', tstdOut, '" -inm 1 "', ...
    tstdOut, '"']);
cicada_group_assert_fsl_nifti_v10(status,msg,tstdOut,keptCount, ...
    'normalized temporal SD stack');
delete([output_dir, '/sub*ses*task*tstd.nii.gz'])

funcmasksOut = fullfile(output_dir,'funcmasks.nii.gz');
[status, msg] = call_fsl(['fslmerge -a "', funcmasksOut, '" ', ...
    strjoin(strcat('"',data_mask_list(image_keep),'"'))]);
cicada_group_assert_fsl_nifti_v10(status,msg,funcmasksOut,keptCount, ...
    'Group functional-mask stack');

maskOut = fullfile(output_dir,'group_funcmask.nii.gz');
[status, msg] = call_fsl(['fslmaths "',funcmasksOut, ...
    '" -Tmin "',maskOut,'"']);
cicada_group_assert_fsl_nifti_v10(status,msg,maskOut,1, ...
    'Group ICA intersection mask');

fractionOut = fullfile(output_dir,'group_funcmask_fraction.nii.gz');
[status, msg] = call_fsl(['fslmaths "',funcmasksOut, ...
    '" -Tmean "',fractionOut,'"']);
cicada_group_assert_fsl_nifti_v10(status,msg,fractionOut,1, ...
    'Group retained-mask fraction');

% Descriptive scan-population maps are distinct from the Group ICA mask.
% They are based on exactly the processed Group QC masks, not additional
% input requests or user-preexcluded acquisitions. Reuse the existing
% canonical retained-scan fraction; do not generate duplicate stacks.
if cicada == 1
    maskCfg = struct();
    maskCfg.maskFiles = data_mask_list;
    maskCfg.imageKeep = logical(image_keep(:));
    maskCfg.scanKeys = "sub-" + regexprep(string(final_qc_table.subject), '^sub-', '') + ...
        "/ses-" + regexprep(string(final_qc_table.session), '^ses-', '') + ...
        "/" + string(final_qc_table.task);
    maskCfg.keptFractionFile = fullfile(output_dir, 'group_funcmask_fraction.nii.gz');
    maskCfg.outputDir = fullfile(output_dir, 'mask_population');
    maskCfg.writeOutputs = true;
    Group_QC.Provenance.MaskPopulation = ...
        cicada_group_mask_population_maps(maskCfg);
    % Avoid embedding a duplicate full row manifest in group_qc.mat.
    Group_QC.Provenance.MaskPopulation = ...
        rmfield(Group_QC.Provenance.MaskPopulation, 'MaskManifest');
end

% do the same thing, but for the data_signal_mask_list (if it exists)
if cicada == 1 && ~isempty(data_signal_mask_list)
    signalMaskStack = fullfile(output_dir,'signal_funcmasks.nii.gz');
    [status, msg] = call_fsl(['fslmerge -a "',signalMaskStack,'" ', ...
        strjoin(strcat('"',data_signal_mask_list(image_keep),'"'))]);
    cicada_group_assert_fsl_nifti_v10(status,msg,signalMaskStack,keptCount, ...
        'signal-constrained functional-mask stack');

    signalIntersection = fullfile(output_dir,'group_signal_funcmask.nii.gz');
    [status, msg] = call_fsl(['fslmaths "',signalMaskStack, ...
        '" -Tmin "',signalIntersection,'"']);
    cicada_group_assert_fsl_nifti_v10(status,msg,signalIntersection,1, ...
        'signal-constrained Group intersection');
end

% Merge expanded direct-data and component-evidence products separately.
% Existing funcmasks.nii.gz, signal_funcmasks.nii.gz, group_funcmask.nii.gz,
% and group_signal_funcmask.nii.gz remain unchanged for compatibility.
if cicada == 1 && exist('support_products_list', 'var')
    Group_QC.support_products_manifest = cicada_group_merge_support_products( ...
        support_products_list, image_keep, output_dir);
end

% Freeze Group ICA selection, 4-D image content and mask *after* Group QC.
% All configurations (including QC-only) produce a reusable, immutable
% selection snapshot. No atlas or MELODIC dependency is required yet.
fprintf('Freezing selected Group ICA inputs (%d scans)...\n',sum(image_keep));
M=cicada_group_ica_manifest('freeze',output_dir,Group_QC, ...
    cleaned_data_list,logical(image_keep(:)));
Group_QC.Provenance.GroupICAInputs=struct( ...
    'ManifestFile',fullfile(output_dir,'group_ica_input_manifest.mat'), ...
    'ManifestSHA256',cicada_task_glm_sha256( ...
        fullfile(output_dir,'group_ica_input_manifest.mat')), ...
    'SelectedScanCount',numel(M.SelectedFiles), ...
    'MaskContentSHA256',M.MaskContentSHA256);
Group_QC.Provenance.GroupMELODIC=struct( ...
    'RequestedRedo',false, ...
    'CommandInvokedThisRun',false, ...
    'ExistingOutputUsedWithoutRerun',false, ...
    'OutputExistsAfterDecision',false, ...
    'InputImageList',fullfile(output_dir,'image_names.txt'), ...
    'InputImageCount',numel(M.SelectedFiles), ...
    'OutputICMap','', ...
    'Command','', ...
    'Status','not_requested_qc_only');
if ~isempty(advisorLinkFile) || ~isempty(advisorReportFile)
    Group_QC.Provenance.TaskTemporalAdvisor=struct( ...
        'SharedLinkFile',advisorLinkFile,'AssessmentFile',advisorReportFile);
end
Group_QC.Provenance.CompletedAtLocal=char(datetime( ...
    'now','Format','yyyyMMdd''T''HHmmss'));
Group_QC.Provenance.Outputs=struct( ...
    'GroupQCMAT',fullfile(output_dir,'group_qc.mat'), ...
    'GroupQCTable',fullfile(output_dir,'group_qc_table.csv'), ...
    'GroupICAInputList',fullfile(output_dir,'image_names.txt'));
Group_Review_Context=cicada_group_make_review_context(Group_QC);
save('group_qc.mat','Group_QC','Group_Review_Context');
provenance_json_file=fullfile(output_dir,'group_qc_provenance.json');
[fid,msg]=fopen(provenance_json_file,'w');
assert(fid>=0,'CICADA:GroupQCProvenanceWrite', ...
    'Cannot save Group QC provenance JSON: %s',msg);
written=fprintf(fid,'%s\n',jsonencode(Group_QC.Provenance));
closed=fclose(fid);
assert(written>0 && closed==0,'CICADA:GroupQCProvenanceWrite', ...
    'Cannot finish Group QC provenance JSON.');
% Always attempt Methods and static review-QC exports from saved results;
% optional human review, Manual CICADA, and graphical display are NOT needed.
cicada_group_methods_export_v01(struct('GroupDir',output_dir));
if write_qc_checkpoints
    cicada_group_attempt_checkpoint('complete',output_dir);
end
if ~run_group_ica
    fprintf('Group QC-only complete; Group MELODIC was not run.\n');
    return;
end

% Backward-compatible all-in-one workflow, now using the same independently
% callable, content-verifying function as QC-only-to-ICA mode.
icaCfg=struct('groupDir',output_dir,'cicadaHome',cicada_home, ...
    'redoMelodic',logical(redo_melodic), ...
    'backgroundFile',background_file,'networkFile',network_file);
cicada_group_ica(icaCfg);
