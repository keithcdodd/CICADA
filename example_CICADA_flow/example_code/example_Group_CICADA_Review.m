%% Review Group CICADA results and optionally adjust IC classifications
% Edit the settings below, then run the script. Start with 'status' or
% 'review'. Change the action as you move through the review process.

%% Paths and Group results
CICADA_script_path = '/path/to/CICADA';
cicada_dir = '/path/to/project/bids_data/derivatives/cicada';
group_qc_home = '/path/to/project/bids_data/derivatives/cicada_group_qc';
task_name = 'rest'; % or e.g. 'nback_run-01'
output_dirname = 'CICADA_auto_ses_01'; % original completed Group run
% After updating QC, enter the new output folder name here. Keep the
% original output_dirname above so all reviews use the same records.
updated_output_dirname = '';

%% What would you like to do?
% 'status'       : summarize QC flags and review progress (no changes).
% 'review'       : open the dashboard to inspect scans and optionally review
%                  ICs in FSLeyes. Creates the review records if needed.
% 'check_manual' : see which scans need Manual CICADA (no changes).
% 'run_manual'   : run Manual CICADA for approved changes after checking.
% 'check_update' : see which scans need updated Group QC (no changes).
% 'update'       : update Group QC after checking; keep previous results.
% 'methods'      : show a draft Methods description and reporting warnings.
action = 'status';
% In the dashboard, select a scan, start an editable review, inspect the ICs
% in FSLeyes, save your proposed labels and return to the dashboard to approve
% or cancel. Saving labels alone is not approval. Do not edit Auto labels.
% Explain why if you review an unflagged scan. Close review windows before
% processing. After approved changes, check and run Manual, then check and
% update Group QC. Repeat as needed; reviewing every scan is not required.
% Use only one reviewer at a time for these records.

%% Optional review preferences (usually leave unchanged)
reviewer_id = ''; % optional; you will be asked for your ID when approving
metric_set = 'review'; % dashboard plots: 'review', 'core', 'extended', 'ic', 'denoising'
auto_advance_review = false; % open next flagged scan after approval
open_staged_csv = false; % also open an editable CSV when reviewing ICs
% Only for an existing review log kept elsewhere. Leave empty for new work.
existing_review_log = '';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Normally no edits are needed below this line.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Find the Group results and review records
addpath(fullfile(CICADA_script_path,'group_qc'),'-begin');
original_group_dir = fullfile(group_qc_home,task_name,output_dirname);
group_dir = original_group_dir;
assert(isfile(fullfile(original_group_dir,'group_qc.mat')), ...
    'Original Group results not found. Run Group CICADA first.');
if ~isempty(updated_output_dirname)
    group_dir = fullfile(group_qc_home,task_name,updated_output_dirname);
end
assert(isfile(fullfile(group_dir,'group_qc.mat')), ...
    'Current Group results not found. Check the Group output folder name.');

% Keep one automatically named review folder beside the original Group
% output. QC updates create new output folders; do not start a new log.
review_dir = fullfile(group_qc_home,task_name,[output_dirname '_IC_review']);
review_log = fullfile(review_dir,'review_log.tsv');
if ~isempty(existing_review_log)
    assert(isfile(existing_review_log),'Existing review log not found.');
    review_log = existing_review_log;
    review_dir = fileparts(review_log);
    assert(~isempty(review_dir),'Supply the full path to the existing review log.');
end
assert(ismember(action,{'status','review','check_manual','run_manual', ...
    'check_update','update','methods'}),'Choose an action listed above.');
fprintf('Current Group QC results: %s\nReview records: %s\n',group_dir,review_dir);
cfg = struct('GroupDir',group_dir,'CicadaRoot',cicada_dir,'Action','status');
if isfile(review_log)
    cfg.ReviewLogFile = review_log;
elseif ~isempty(updated_output_dirname)
    error('Review log missing. Reuse the original review records when updating QC.');
end

%% Check review status and run the selected action
switch action
    case 'status'
        status = cicada_group_review_workflow(cfg);
        % On a server, inspect group_qc_table.csv and saved QC figures.

    case 'review'
        % Create the log only when starting a review; never replace it.
        if ~isfile(review_log)
            assert(~isfolder(review_dir), ...
                'Review folder already exists without its log. Inspect it before starting a new review.');
            status = cicada_group_review_workflow(cfg);
            keys = string(status.Result.Queue.scan_key);
            assert(~isempty(keys) && numel(unique(keys))==numel(keys), ...
                'Expected one unique scan key per Group acquisition.');
            blank = repmat("",numel(keys),1);
            L = table(keys,repmat("pending",numel(keys),1),blank,blank,blank,blank,blank, ...
                'VariableNames',{'scan_key','review_status','final_source_stage', ...
                'manual_change_reason','reviewer_id','reviewed_on','notes'});
            [ok,msg] = mkdir(review_dir);
            assert(ok,'Could not create review folder: %s',msg);
            assert(~isfile(review_log),'Review log already exists. Reuse it.');
            writetable(L,review_log,'FileType','text','Delimiter','\t');
        end
        cfg.Action = 'qc_dashboard';
        cfg.MetricSet = metric_set;
        cfg.ReviewLogFile = review_log;
        cfg.ReviewWorkspaceRoot = fullfile(review_dir,'staging');
        cfg.ReviewerID = reviewer_id;
        cfg.AutoAdvanceReview = auto_advance_review;
        cfg.OpenStagedCSV = open_staged_csv;
        dashboard = cicada_group_review_workflow(cfg);

    case {'check_manual','run_manual'}
        assert(isfile(review_log),'Choose review first to record IC decisions.');
        cfg.Action = 'manual_batch_preflight';
        pending = cicada_group_review_workflow(cfg);
        disp(pending.Result);
        if strcmp(action,'run_manual')
            cfg.Action = 'manual_batch_run';
            cfg.ConfirmRun = true;
            applied = cicada_group_review_workflow(cfg);
        end

    case {'check_update','update'}
        assert(isfile(review_log),'Reuse the review log from the original Group run.');
        cfg.Action = 'refresh_preview';
        preview = cicada_group_review_workflow(cfg);
        disp(preview.Result);
        if strcmp(action,'update')
            cfg.Action = 'refresh';
            cfg.ConfirmRefresh = true;
            refreshed = cicada_group_review_workflow(cfg);
            if ~refreshed.NoChanges
                group_dir = char(refreshed.Result.OutputDir);
                [~,updated_output_dirname] = fileparts(group_dir);
                fprintf('\nFor your next review, set this at the top of the script:\n');
                fprintf('updated_output_dirname = ''%s'';\n',updated_output_dirname);
            end
            fprintf('Current Group QC results: %s\n',group_dir);
        end
        % Updating QC does not regenerate the full Group image preparation.
        % Run Group again when new prepared images are needed.

    case 'methods'
        assert(isfile(review_log),'No review log found. Choose review first.');
        cfg.Action = 'methods_preview';
        methodsResult = cicada_group_review_workflow(cfg);
        disp(methodsResult.Result.SupplementaryMethodsDraft);
        disp(methodsResult.Result.ManuscriptMethodsWarnings);
end
