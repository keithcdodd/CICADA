function cicada_group_qc(cicada_home, group_qc_home, task_name, output_dirname, ...
    file_tag, voxelwise_scale_flag, smoothing_kernel, fpass, detrended_degree, ...
    redo_melodic, sub_ids, ses_ids, excludes, adjusteds, compare_tag, task_event_files, ...
    subject_level_data_table, temporal_cleanup_mode, bids_root)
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

% redo_melodic: whether or not to rerun the group melodic if it was already
% run. 0 to not rerun, 1 to rerun regardless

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

% set up folders for outputs:
% Create output_dir, if it does not already exist:
output_dir = fullfile(group_qc_home, task_name, output_dirname); % because they should ALL be the same, and specified to task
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

Group_QC.Provenance.Configuration = struct( ...
    'TaskName', task_name, ...
    'InputFileTag', file_tag, ...
    'ComparisonTag', compare_tag, ...
    'SmoothingFWHMmm', smoothing_kernel, ...
    'VoxelwiseScalingEnabled', logical(voxelwise_scale_flag));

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
samps = max([500, round(10000/num_runs)]);
for idx = 1:num_runs
    sub_id = sub_ids{idx};
    ses_id = ses_ids{idx};
    bad_data = excludes{idx}; % needs to be '1' for bad data, or '0' for OK data
    manually_adjusted = adjusteds{idx}; % needs to be '1' for manually adjsuted, '0' for not
    task_event_file = task_event_files{idx};

    if ~isempty(subject_level_data_table)
        curr_demographics = subject_level_data_table(string(subject_level_data_table.subject) == string(sub_id), :);
        curr_demographics.subject = [];
    else
        curr_demographics = table();
    end

    fprintf(['\nRunning sub ', sub_id, ' ses ', ses_id, ' task ', task_name, '\n'])

    % if bad data, whole run needs to be skipped and not included in qc
    % (use continue)
    if ~strcmp(bad_data, '0')
        % this is bad data from the get go (recognized previously, like
        % with mriqc, or at time of scan), do not include in group qc
        % analysis
        bad_data_prefixes{bd} = ['sub-', sub_id, '_ses-', ses_id, '_task-', task_name];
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

    compare_file_info = dir([cleaned_dir, '/sub*ses*task*', task_name, '*_' compare_tag, '_*.nii.gz']); % need to make sure this is not the same as cleaned file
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
    fprintf('Detrending, Filtering, & Smoothing Cleaned Data and Copying to Group Data Folder...\n')
    temporal_transform_requested = ...
        ~isempty(fpass) || ...
        (isnumeric(detrended_degree) && ...
         ~isempty(detrended_degree) && ...
         detrended_degree > 0);

    if cicada == 1 && ...
            strcmp(temporal_cleanup_mode, 'matched') && ...
            temporal_transform_requested

        fprintf([ ...
            'Preparing CICADA cleaned data with MATCHED temporal/ICA ', ...
            'processing...\n']);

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
            'GroupDriver', which('cicada_group_qc'), ...
            'MatchedCleaner', which('cicada_matched_temporal_cleanup'), ...
            'TemporalTransform', which('cicada_temporal_transform'), ...
            'SpatialSmoothing', which('cicada_spatial_smooth_write'), ...
            'GeometryValidator', which('cicada_assert_nifti_geometry'), ...
            'SmoothingConversion', which('cicada_fwhm_mm_to_sigma_vox'), ...
            'HashingHelper', which('cicada_task_glm_sha256'));
        if voxelwise_scale_flag == 1
            recipe_cfg.codeFiles.VoxelwiseScale = which('voxelwise_scale');
        end
        recipe_cfg.requestedProcessing = struct( ...
            'EffectiveProcessingPath', 'matched_temporal_ica', ...
            'DetrendDegree', detrended_degree, ...
            'RequestedFrequencyRangeHz', fpass, ...
            'GaussianFWHMmm', smoothing_kernel, ...
            'VoxelwiseScalingEnabled', logical(voxelwise_scale_flag), ...
            'ProcessingMaskRole', 'broad_funcmask_not_analysis_quality');
        producer_ticket = cicada_group_producer_recipe_v01('begin',recipe_cfg);

        [cleaned_file, cleaned_temporal_info] = ...
            cicada_matched_temporal_cleanup( ...
                orig_file, ...
                cleaned_file, ...
                task_dir, ...
                funcmask, ...
                data_dir, ...
                smoothing_kernel, ...
                fpass, ...
                detrended_degree, ...
                IC_selection_text);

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
    fprintf('Detrending, Filtering, & Smoothing Compare Data and Copying to Group Data Folder...\n')
    compare_file = detrend_filter_smooth(compare_file, funcmask, data_dir, smoothing_kernel, fpass, detrended_degree);

    fprintf('Detrending, Filtering, & Smoothing Orig Data and Copying to Group Data Folder...\n')
    orig_file = detrend_filter_smooth(orig_file, funcmask, data_dir, smoothing_kernel, fpass, detrended_degree);

    if voxelwise_scale_flag == 1
        fprintf('Performing Voxel-wise Scaling to Mean 100\n')
        cleaned_file = voxelwise_scale(cleaned_file); % voxelwise scale each voxel to mean 100
        compare_file = voxelwise_scale(compare_file); % voxelwise scale each voxel to mean 100
        orig_file = voxelwise_scale(orig_file); % voxelwise scale each voxel to mean 100
    end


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
        'ICSelectionFile', selection_source, ...
        'EffectiveProcessingPath', processing_path, ...
        'TemporalTransformRequested', ...
            logical(temporal_transform_requested), ...
        'TemporalProcessing', cleaned_temporal_info, ...
        'SpatialProcessing', spatial_info);

    % OK, now FINALLY loop through cleaned_dir files, and run qc for all of them!
    % then finally individually grab relevant qc
    fprintf('Now calculating QC\n')
    [cleaned_data, data_mask, data_signal_mask, signalandnoise_overlap, cleaned_qc_table, ...
        cleaned_qc_corrs_table, cleaned_qc_photo_paths, ...
        compare_qc_table, compare_qc_corrs_table, ...
        orig_qc_table, orig_qc_corrs_table, support_products] = cicada_get_qc(cleaned_dir, cleaned_file, compare_file, orig_file, samps, curr_demographics);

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
fprintf('\n Done with calculating subject data\n')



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
    % add in bold to high freq ratio, if cicada based
    boldfreq_highfreq = final_qc_table.BOLDfreq ./ final_qc_table.Highfreq;
    final_qc_table.boldfreq_highfreq_ratio = boldfreq_highfreq;
    Group_QC.boldfreq_highfreq_ratio = boldfreq_highfreq;

    % Number of total ICs (if very low -- bad data all round)
    Group_QC.low_number_total_ics = (isoutlier(final_qc_table.number_total_ics, "median")) & (final_qc_table.number_total_ics < mean(final_qc_table.number_kept_ics));
    % Low GM coverage, regular and jaccard 'gm_coverage_by_signal', 'signal_overlap_with_gm'
    Group_QC.low_gm_coverage_by_signal = (isoutlier(final_qc_table.gm_coverage_by_signal, "median")) & (final_qc_table.gm_coverage_by_signal < mean(final_qc_table.gm_coverage_by_signal));
    Group_QC.low_signal_overlap_with_gm = (isoutlier(final_qc_table.signal_overlap_with_gm, "median")) & (final_qc_table.signal_overlap_with_gm < mean(final_qc_table.signal_overlap_with_gm));
    Group_QC.low_gm_jaccard = ...
        (isoutlier(final_qc_table.gm_signal_jaccard, "median")) & ...
        (final_qc_table.gm_signal_jaccard < ...
         mean(final_qc_table.gm_signal_jaccard));    

    % Fraction Signal Variance Kept (low would suggest there are very few good 
    % number of ICs (too swamped by noise) and it does not explain much of the data):
    Group_QC.low_ics_labeled_signal = (final_qc_table.number_kept_ics < 3); % If number kept ICs is less than 3, it cannot be good. And this is an extremely lenient cut off.
    Group_QC.low_fraction_signal_variance_kept = (isoutlier(final_qc_table.fraction_signal_variance_kept, "median")) & (final_qc_table.fraction_signal_variance_kept < mean(final_qc_table.fraction_signal_variance_kept));

    % Signal (The kept ICs should contain a fair amount of GM/Signal region
    % overlap)
    Group_QC.low_GM = (isoutlier(final_qc_table.GM, "median")) & (final_qc_table.GM < mean(final_qc_table.GM));

    % Smoothing
    Group_QC.low_Smoothing = (isoutlier(final_qc_table.Smoothing_Retention, "median")) & (final_qc_table.Smoothing_Retention < mean(final_qc_table.Smoothing_Retention));

    % BOLD freq / highfreq ratio
    Group_QC.low_boldfreq_highfreq_ratio = (isoutlier(boldfreq_highfreq, "median")) & (boldfreq_highfreq < mean(boldfreq_highfreq));

    % Power/frequency Overlap
    % if task data, take into account task power overlap
    Group_QC.low_general_power_overlap = (isoutlier(final_qc_table.general_power_overlap, "median")) & ...
        (final_qc_table.general_power_overlap < mean(final_qc_table.general_power_overlap));

    if sum(cell2mat(task_event_file_exist_list)) > 0 % so there are task event files!
        fprintf('Found task event files, so using best task power overlap.\n')
        Group_QC.low_besttask_power_overlap = (isoutlier(final_qc_table.besttask_power_overlap, "median")) & ...
        (final_qc_table.besttask_power_overlap < mean(final_qc_table.besttask_power_overlap));

        Group_QC.low_best_power_overlap_norm = (isoutlier(final_qc_table.best_power_overlap_norm, "median")) & ...
        (final_qc_table.best_power_overlap_norm < mean(final_qc_table.best_power_overlap_norm));

        Group_QC.low_power_overlap = Group_QC.low_general_power_overlap | Group_QC.low_boldfreq_highfreq_ratio | Group_QC.low_besttask_power_overlap;
    else
        % else it is resting state
        fprintf('No Task event files. Assumed to be resting state.\n')
        Group_QC.low_power_overlap = Group_QC.low_general_power_overlap;
    end


    % High DVARS_Corr
    Group_QC.high_DVARS_corr = (isoutlier(abs(final_qc_table.DVARS_GM_mean_abs_corr), "median")) & (abs(final_qc_table.DVARS_GM_mean_abs_corr) > median(abs(final_qc_table.DVARS_GM_mean_abs_corr)));

    % High FD_Corr
    Group_QC.high_FD_corr = (isoutlier(abs(final_qc_table.FD_GM_mean_abs_corr), "median")) & (abs(final_qc_table.FD_GM_mean_abs_corr) > median(abs(final_qc_table.FD_GM_mean_abs_corr)));

    % if the mean is above 0.15 in both, it often looks bad in QC!
    Group_QC.high_retained_motion = (abs(final_qc_table.DVARS_GM_mean_abs_corr) >= 0.15) | (abs(final_qc_table.FD_GM_mean_abs_corr) >= 0.15); % 0.15 is when QC plots tend to really break down visually. This is still liberally keeping data.


    % Low GM_NotGM_mean_var_prop (high GM variance and low NotGM variance
    % would occur in high signal and low noise data)
    % GM_NotGM_mean_var_prop is GM temporal variance divided by
    % NotGM temporal variance
    Group_QC.low_GM_NotGM_mean_var_prop = (isoutlier(final_qc_table.GM_NotGM_mean_var_prop, "median")) & (final_qc_table.GM_NotGM_mean_var_prop < median(final_qc_table.GM_NotGM_mean_var_prop));


    % combine to get overall outliers
    %Group_QC.cicada_outliers = logical(Group_QC.low_number_total_ics + ...
    %    Group_QC.low_fraction_signal_variance_kept + Group_QC.low_GM + ...
    %    Group_QC.low_Smoothing + Group_QC.low_power_overlap + ...
    %    Group_QC.low_gm_coverage_by_signal + Group_QC.low_signal_overlap_with_gm + Group_QC.low_gm_jaccard);

    % Selected-cleaning warning versus exclusion screening are distinct.
    % For Manual: exclude for poor improvement only when both Auto and
    % Manual classifications fail this same IC-feature screen.
    Group_QC.poorly_improved = cell2mat(poorly_improved_list)';
    Group_QC.improvement_screen_failed = cell2mat(improvement_screen_failed_list)';

    % Other QC criteria assess the actually selected cleaned data.
    % The improvement screen prevents a manual reclassification from
    % rejecting a scan solely because one IC-feature metric decreased
    % when the Auto classification passed the same screen.
    cicada_outliers = logical(Group_QC.high_retained_motion + Group_QC.low_gm_jaccard + Group_QC.low_GM_NotGM_mean_var_prop + Group_QC.low_power_overlap + Group_QC.low_boldfreq_highfreq_ratio + Group_QC.low_ics_labeled_signal + Group_QC.improvement_screen_failed);
    Group_QC.cicada_outliers = cicada_outliers;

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

bids_root = fileparts(fileparts(cicada_home));

if isfile(fullfile(bids_root, 'dataset_description.json'))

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

% merge signalandnoise_overlap into a 4D file, if CICADA
if cicada == 1
    merge_signalandnoise_overlap_command = ['fslmerge -a ', output_dir, '/signal_noise_overlaps.nii.gz ', strjoin(signalandnoise_overlap_list(image_keep))];
    [~, ~] = call_fsl(merge_signalandnoise_overlap_command);
end

% merge temporal standard deviation files
merge_tstds_command = ['fslmerge -a ', output_dir, '/temporal_standard_deviations.nii.gz ', strjoin(tstd_list(image_keep))];
[~, ~] = call_fsl(merge_tstds_command);
% then you can delete the extras after merging!
delete([output_dir, '/sub*ses*task*tstd.nii.gz'])
[~, ~] = call_fsl(['fslmaths ', output_dir, '/temporal_standard_deviations.nii.gz -inm 1 ', output_dir '/temporal_standard_deviations.nii.gz']);

% merge func masks as well!
merge_funcmasks_command = ['fslmerge -a ', output_dir, '/funcmasks.nii.gz ', strjoin(data_mask_list(image_keep))];
[status, msg] = call_fsl(merge_funcmasks_command);

if status ~= 0
    error('CICADA:GroupMaskMergeFailure', ...
        'Failed to generate funcmasks.nii.gz: %s', ...
        char(string(msg)));
end

% and calculate a Tmin of data masks (where there is funcmask overlap
% across all subects)
funcmask_overlap_command = ['fslmaths ', output_dir, '/funcmasks.nii.gz -Tmin ', output_dir, '/group_funcmask.nii.gz'];
[status, msg] = call_fsl(funcmask_overlap_command);

if status ~= 0
    error('CICADA:GroupMaskIntersectionFailure', ...
        'Failed to generate group_funcmask.nii.gz: %s', ...
        char(string(msg)));
end

group_fraction_command = ...
    ['fslmaths "', output_dir, ...
     '/funcmasks.nii.gz" -Tmean "', ...
     output_dir, '/group_funcmask_fraction.nii.gz"'];

[status, msg] = call_fsl(group_fraction_command);

if status ~= 0
    error('CICADA:GroupMaskFractionFailure', '%s', msg);
end

% do the same thing, but for the data_signal_mask_list (if it exists)
if cicada == 1 && ~isempty(data_signal_mask_list)
    merge_funcmasks_signal_command = ['fslmerge -a ', output_dir, '/signal_funcmasks.nii.gz ', strjoin(data_signal_mask_list(image_keep))];
    [~, ~] = call_fsl(merge_funcmasks_signal_command);

    % and calculate a Tmin of data masks (where there is funcmask overlap
    % across all subects)
    funcmask_signal_overlap_command = ['fslmaths ', output_dir, '/signal_funcmasks.nii.gz -Tmin ', output_dir, '/group_signal_funcmask.nii.gz'];
    [~, ~] = call_fsl(funcmask_signal_overlap_command);
end

% Merge expanded direct-data and component-evidence products separately.
% Existing funcmasks.nii.gz, signal_funcmasks.nii.gz, group_funcmask.nii.gz,
% and group_signal_funcmask.nii.gz remain unchanged for compatibility.
if cicada == 1 && exist('support_products_list', 'var')
    Group_QC.support_products_manifest = cicada_group_merge_support_products( ...
        support_products_list, image_keep, output_dir);
end

% Potential Future Idea: After group MELODIC, make automatic decisions on signal or
% noise like ICs, based on spatial map and back projections of power
% spectrum.. etc.

% Run Group MELODIC
% First, make text file of the image names
% will need a text file where separated by commas (no spaces) and then in
% the melodic call $(cat )
% Make sure to not include data files that were designated as bad enough to
% remove
data_files = cleaned_data_list;
all_data_files = data_files;
data_files = all_data_files(image_keep); % removing cicada_outliers if they exist
writecell(data_files, 'image_names.txt')
group_funcmask_file = fullfile(pwd, 'group_funcmask.nii.gz');

% Resample mni to be the background image for melodic
flirt_command = ['flirt -ref group_funcmask.nii.gz -in ', background_file, ' -out mni_resampled.nii.gz -usesqform -applyxfm'];
[~, ~] = call_fsl(flirt_command);

% If you want to specify how many ICs to make:
%Group_ICA_command = ['melodic --in=$(cat image_names.txt) --outdir=melodic --Ostats -m mean_funcmask_thresh.nii.gz --bgimage=mni_resampled.nii.gz -d ', num2str(num_ICs), ' --nobet --mmthresh=0.5 --report --tr=', num2str(tr)];
% Vs.: let Melodic decide on number of ICs (preferred)
Group_ICA_command = ['melodic --in=$(cat image_names.txt) --outdir=melodic --Ostats -m group_funcmask.nii.gz --bgimage=mni_resampled.nii.gz --nobet --mmthresh=0.5 --report --tr=', num2str(tr)];

%% Record inputs that determine Group MELODIC reuse.
% This record is saved only after a successful MELODIC run.

GroupICAInputs = struct();

GroupICAInputs.Mask = ...
    niftiread(group_funcmask_file) > 0;

GroupICAInputs.DataFiles = string(data_files(:));

GroupICAInputs.SmoothingKernel = smoothing_kernel;
GroupICAInputs.Fpass = fpass;
GroupICAInputs.DetrendDegree = detrended_degree;
GroupICAInputs.VoxelwiseScaleFlag = voxelwise_scale_flag;
GroupICAInputs.TemporalCleanupMode = string(temporal_cleanup_mode);

GroupICAInputs.Command = string(Group_ICA_command);

icaInputsFile = fullfile( ...
    output_dir, 'melodic', 'cicada_group_ica_inputs.mat');

%% Prevent reuse of Group MELODIC with changed inputs.

existingICA = fullfile( ...
    output_dir, 'melodic', 'melodic_IC.nii.gz');

if redo_melodic == 0 && isfile(existingICA)

    if ~isfile(icaInputsFile)
        error('CICADA:UnverifiedGroupMELODIC', ...
            ['Existing Group MELODIC has no saved input record. ' ...
             'Run once with redo_melodic = 1.']);
    end

    previous = load(icaInputsFile, 'GroupICAInputs');

    if ~isfield(previous, 'GroupICAInputs') || ...
            ~isequaln(previous.GroupICAInputs, GroupICAInputs)

        error('CICADA:StaleGroupMELODIC', ...
            ['Group ICA mask, scan selection, or recorded ' ...
             'processing settings have changed. ' ...
             'Rerun with redo_melodic = 1.']);
    end

    fprintf('Existing Group MELODIC inputs verified.\n');
end

% Track whether Group MELODIC was actually invoked this run.
group_melodic_invoked = false;

if redo_melodic == 0
    if ~isfile('./melodic/melodic_IC.nii.gz') 
        % if melodic clearly did not finish last time, re do it.
        if isfolder('melodic')
            rmdir('melodic', 's')
        end
        fprintf(['Running: ', Group_ICA_command, '\n'])
        group_melodic_invoked = true;
        [status, msg] = call_fsl(Group_ICA_command);

        if status ~= 0
            error('CICADA:GroupMELODICFailed', ...
                'Group MELODIC failed: %s', msg);
        end

        fprintf('Done with Group ICA (Melodic)\n\n')
    end
elseif redo_melodic == 1
    if isfolder('melodic')
        rmdir('melodic', 's')
    end

    fprintf(['Running: ', Group_ICA_command, '\n'])
    group_melodic_invoked = true;
    [status, msg] = call_fsl(Group_ICA_command);

    if status ~= 0
        error('CICADA:GroupMELODICFailed', ...
            'Group MELODIC failed: %s', msg);
    end

    fprintf('Done with Group ICA (Melodic)\n\n')
end


%% Record Group MELODIC execution provenance

group_melodic_output = fullfile( ...
    output_dir, 'melodic', 'melodic_IC.nii.gz');

%% Save input record after successful Group ICA execution.

if group_melodic_invoked

    if ~isfile(group_melodic_output)
        error('CICADA:MissingGroupMELODIC', ...
            'Group MELODIC did not produce melodic_IC.nii.gz.');
    end

    save(icaInputsFile, 'GroupICAInputs', '-v7');
end

Group_QC.Provenance.GroupMELODIC = struct( ...
    'RequestedRedo', logical(redo_melodic == 1), ...
    'CommandInvokedThisRun', group_melodic_invoked, ...
    'ExistingOutputUsedWithoutRerun', ...
        ~group_melodic_invoked && isfile(group_melodic_output), ...
    'OutputExistsAfterDecision', isfile(group_melodic_output), ...
    'InputImageList', fullfile(output_dir, 'image_names.txt'), ...
    'InputImageCount', numel(data_files), ...
    'OutputICMap', group_melodic_output, ...
    'Command', Group_ICA_command);

% create ICprobabilities combined in melodic folder (good for making masks
% later at 100% probability, for example).
% first get to qc folder in bash
out = system(['cd ', output_dir], '-echo');
[~, str] = system('ls ./melodic/stats/probmap_* | sort -V');
probmapnames = regexprep(str, '\s+', ' '); % convert newlines to spaces
command = ['fslmerge -t ./melodic/ICprobabilities.nii.gz ', probmapnames];
[~, ~] = call_fsl(command);

% And load this now, 4th dimension is the ICs
IC_probs = niftiread('./melodic/ICprobabilities.nii.gz');
IC_probs_info = niftiinfo('./melodic/ICprobabilities.nii.gz');
IC_probs_mask = logical(IC_probs > 0.99); % keeps only very best overlap

% grab melodic file too - can be good for later images
IC_mel = niftiread('./melodic/melodic_IC.nii.gz');
IC_mel_info = niftiinfo('./melodic/melodic_IC.nii.gz');

% Update headers for 3D images
IC_3D_info = IC_probs_info;
IC_3D_info.ImageSize = IC_3D_info.ImageSize(1:end-1);
IC_3D_info.PixelDimensions = IC_3D_info.PixelDimensions(1:end-1);
IC_3D_info.Datatype = 'single';

% Also go through melodic output and calculate overlap % of IC to each
% network between the 7 networks, which can be useful
networks_combined = niftiread(network_file);
%networks_info = niftiinfo(network_file);

% Break it up into the 7 networks in the 4th dimension
networks = zeros([size(networks_combined),7]);
for i1 = 1:7
    networks(:,:,:,i1) = logical(networks_combined == i1);
end

Group_QC.networks = networks;
Group_QC.IC_probs_mask = IC_probs_mask; % 99% mask
Group_QC.data_files = data_files;
network_names = {'Visual', 'Sensorimotor', 'Dorsal Attention', 'Salience', 'Executive', 'Default', 'Subcortical'};
IC_assignment_table = assign_ICs_to_networks_clust(networks, IC_probs_mask, network_names);

% Also just write out the melodic ICs that are maintained overall!
kept_ICs_mel = IC_mel(:,:,:, IC_assignment_table.IC_Index);
IC_mel_info.Datatype = 'single';
IC_mel_info.ImageSize = [IC_mel_info.ImageSize(1:end-1), length(IC_assignment_table.IC_Index)];
niftiwrite(cast(kept_ICs_mel, 'single'), 'IC_mel_networks', IC_mel_info, 'Compressed', true)

% record table
writetable(IC_assignment_table, 'IC_assignment_table.csv', 'Delimiter',',')

networks_IC_probs = IC_probs(:,:,:,IC_assignment_table.IC_Index);
niftiwrite(cast(networks_IC_probs, 'single'), 'IC_probs_networks', IC_mel_info, 'Compressed', true) % max of probability files for related networks


% make files for masking each network and maximum z score too
networks_IC_probs_mask = zeros(size(networks));
networks_IC_mel_max = zeros(size(networks));
for i1 = 1:max(IC_assignment_table.Assigned_Network)

    curr_network_ICs = IC_assignment_table.IC_Index(IC_assignment_table.Assigned_Network == i1);

    % writeout IC prob network file:
    networks_IC_probs_mask(:,:,:,i1) = max(IC_probs(:,:,:, curr_network_ICs),[], 4);

    % write out melodic max version, a solid reference
    curr_network_IC_mel = IC_mel(:,:,:, curr_network_ICs);
    [~, max_pos_abs_z] = max(abs(curr_network_IC_mel),[],4, 'linear');
    networks_IC_mel_max(:,:,:,i1) = curr_network_IC_mel(max_pos_abs_z); % will follow the sign now
end

IC_3D_info = IC_probs_info;
IC_3D_info.Datatype = 'single';
IC_3D_info.ImageSize = [IC_probs_info.ImageSize(1:end-1), size(networks,4)];

niftiwrite(cast(networks_IC_probs_mask, 'single'), 'IC_mask_networks', IC_3D_info, 'Compressed', true) % mask of max 99%+ probability for related networks
niftiwrite(cast(networks_IC_mel_max, 'single'), 'IC_mel_networks_zmax', IC_3D_info, 'Compressed', true) % maximum (positive or negative) z values for ICs in network

% OK, and then we can also just sort group IC from most to least gray
% matter
% Grab DVARS and FD though so you can easily measure correlations too
% Keep QC metadata aligned with retained MELODIC images.
kept_qc_table = group_qc_table(logical(image_keep(:)), :);

assert(height(kept_qc_table) == numel(data_files), ...
    'Retained subject metadata and image counts do not match.');

subj_func_files = data_files;
DVARS_all = {};
FD_all = {};
notGM_all = {};
for i1 = 1:length(data_files)
    curr_subj_home = fullfile(cicada_home, ...
        kept_qc_table.subject{i1}, ...
        kept_qc_table.session{i1}, ...
        kept_qc_table.task{i1});

    % grab notGM mask
    curr_notGM_mask = [curr_subj_home, '/region_masks/NotGM_mask.nii.gz'];
    notGM_all{end+1} = curr_notGM_mask;

    if exist([curr_subj_home, '/confounds_timeseries.tsv'], 'file') ~= 0
        confound_place = [curr_subj_home, '/confounds_timeseries.tsv'];
        % if it is a .tsv, then it should be tab delimited.
        allconfounds = readtable(confound_place, 'FileType', 'text', 'Delimiter', '\t');
    elseif exist([curr_subj_home, '/confounds_timeseries.csv'], 'file') ~= 0
        confound_place = [curr_subj_home, '/confounds_timeseries.csv'];
        % matlab can natively read csv no problem. CSV is probably better.
        allconfounds = readtable(confound_place);
    else
        fprintf('ERROR: Cannot find confounds_timeseries as either csv or tsv?\n')
        return;
    end
    curr_DVARS = table2array(allconfounds(:,{'dvars'}));
    curr_FD = table2array(allconfounds(:,{'framewise_displacement'}));

    DVARS_all{end+1} = curr_DVARS;
    FD_all{end+1} = curr_FD;

    %% grab HRF information:
    mat_file = [curr_subj_home, '/ic_auto_selection/DecisionVariables_Auto.mat'];
    S = load(mat_file);

    if isfield(S.Data, 'HRF_task')
        hrf_general_power = S.Data.HRF_general.hrf_power_interp_norm;
        hrf_task_power = S.Data.HRF_task.hrf_power_norm;
        hrf_conditions = S.Data.Task.hrf_conditions;
    else
        hrf_general_power = S.Data.HRF_general.hrf_power_interp_norm;
        hrf_task_power = [];
        hrf_conditions = [];
    end
end

% Now output general group IC results with information that can be helpful
% in deciding if true signal or not. (Power spectra, GM overlap, timeseries
% correlations)
% make sure to test with task data too
T_results = rank_ICs_by_group_NSP(output_dir, IC_mel, group_funcmask_file, subj_func_files, notGM_all, tr, FD_all, DVARS_all, hrf_general_power, hrf_task_power, hrf_conditions);

writetable(T_results, 'group_ic_auto_selection.csv', 'Delimiter', ',')


%% Finalize and save GroupCICADA provenance

Group_QC.Provenance.CompletedAtLocal = char(datetime( ...
    "now", "Format", "yyyyMMdd'T'HHmmss"));

Group_QC.Provenance.Outputs = struct( ...
    'GroupQCMAT', fullfile(output_dir, 'group_qc.mat'), ...
    'GroupQCTable', fullfile(output_dir, 'group_qc_table.csv'), ...
    'GroupICAInputList', fullfile(output_dir, 'image_names.txt'));

% Serialize the compact provenance record, not the full Group_QC
% structure, which also contains large imaging data.
provenance_json_text = jsonencode(Group_QC.Provenance);

% Preserve the original MATLAB output, now including provenance.
save('group_qc.mat', 'Group_QC', 'T_results');

% Write the standalone JSON provenance record.
provenance_json_file = fullfile( ...
    output_dir, 'group_qc_provenance.json');

[fid, msg] = fopen(provenance_json_file, 'w');

assert(fid ~= -1, ...
    'Cannot create GroupCICADA provenance JSON: %s', msg);

bytes_written = fprintf(fid, '%s\n', provenance_json_text);
close_status = fclose(fid);

assert(bytes_written > 0 && close_status == 0, ...
    'Failed to write GroupCICADA provenance JSON.');

fprintf('Saved GroupCICADA provenance: %s\n', ...
    provenance_json_file);