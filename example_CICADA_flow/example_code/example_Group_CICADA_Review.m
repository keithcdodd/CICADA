%% Example: Optional, but recommended, Group QC inspection and selective IC review
% Run AFTER an initial Group CICADA QC output exists. This script only
% checks saved outputs and optionally opens a read-only review dashboard.
% It does NOT run Manual CICADA, change IC labels, alter reviewer records,
% refresh Group QC, or launch Group ICA. See How to Run Group CICADA.

CICADA_script_path = '/ABS/PATH/TO/CICADA';
cicada_dir = '/ABS/PATH/TO/bids_data/derivatives/cicada';
group_qc_home = '/ABS/PATH/TO/bids_data/derivatives/cicada_group_qc';
task_name = 'rest';
output_dirname = 'CICADA_auto_ses_01'; % the existing Group QC output name
group_dir = fullfile(group_qc_home,task_name,output_dirname);
review_log = '/ABS/PATH/TO/EXISTING_REVIEW_LOG.tsv';

addpath(fullfile(CICADA_script_path,'group_qc'),'-begin');
assert(isfile(fullfile(group_dir,'group_qc.mat')), ...
    'Run Group QC first; group_qc.mat was not found.');

% 1. Review the automatic flags and their reasons, without writing.
cfg = struct('GroupDir',group_dir,'CicadaRoot',cicada_dir);
if isfile(review_log), cfg.ReviewLogFile=review_log; end
cfg.Action = 'status';
status = cicada_group_review_workflow(cfg);

% 2. Always available even on noninteractive servers:
%    group_qc_table.csv and saved Group QC figures under group_dir.
%    CICADA outliers indicate default Group ICA exclusion, not an
%    independent verdict on all possible downstream analyses.

% 3. Optional desktop-only interactive review; never required on a server.
openDashboard = false; % SET true only when MATLAB interactive graphics work
if openDashboard
    cfg.Action = 'qc_dashboard';
    cfg.MetricSet = 'review'; % eight complementary descriptive QC panels
    figureResult = cicada_group_review_workflow(cfg);
end

% 4. Publication-style, preliminary Methods and separate verification list.
%    This requires an existing authoritative review log. The review log
%    must be maintained by the guarded staged-review/Manual workflow.
if isfield(cfg,'ReviewLogFile')
    cfg.Action = 'methods_preview';
    methodsResult = cicada_group_review_workflow(cfg);
    disp(methodsResult.Result.SupplementaryMethodsDraft);
    disp(methodsResult.Result.ManuscriptMethodsWarnings);
else
    fprintf('No review log supplied; skipping Methods preview.\n');
end

% 5. OPTIONAL human review of flagged or deliberately chosen unflagged
%    scans: review_next/review stages a temporary checker only; preview
%    proposed changes, explicitly approve them, then run Manual CICADA
%    and refresh QC using the guarded workflow. Do NOT edit Auto labels
%    or infer human sign-off just because a viewer was opened.
%    Refer to cicada_group_review_workflow.m for action-specific guards.
%    Keep initial Auto-only QC, refresh iterations, and review-event history.
%    A small sample of unflagged ordinary-looking scans may also be viewed
%    to challenge potential blind spots; no automatic new cutoff is implied.

% No commands below this line run automatically.
