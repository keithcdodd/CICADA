function R = cicada_group_outlier_review_refresh(QC, cfg)
% CICADA_GROUP_OUTLIER_REVIEW_REFRESH Reclassify existing Group QC metrics.
% DEVELOPMENT / READ-ONLY. Does not run preprocessing, Group ICA, or write.
% Requires cicada_group_classify_outliers.m (tested separately).
%
% R = cicada_group_outlier_review_refresh(group_qc_table, struct(...
%     'taskEventsPresent',false, ...
%     'everFlaggedKeys',string.empty(0,1), ...
%     'reviewedKeys',string.empty(0,1)));
%
% Inputs are PER-SCAN QC METRICS from one coherent Group recipe/cohort.
% NEVER combine different temporal processing, smoothing, mask, or code
% versions without separate provenance verification. If a Manual update
% occurred, recompute and verify that scan's intrinsic QC metrics first.
%
% "New" means not in EVER-FLAGGED history; unreviewed means currently
% flagged but not in the explicit REVIEWED history. Remaining persistent
% flagged scans need not be corrected or excluded automatically.

if nargin < 2 || ~isstruct(cfg)
    error('CICADA:ReviewRefresh:Config', 'cfg struct is required.');
end
if ~isfield(cfg,'taskEventsPresent') || ...
        ~isscalar(cfg.taskEventsPresent) || ...
        ~islogical(cfg.taskEventsPresent)
    error('CICADA:ReviewRefresh:TaskMode', ...
        'cfg.taskEventsPresent must be explicit logical scalar.');
end
if ischar(QC) || (isstring(QC) && isscalar(QC))
    assert(isfile(QC),'QC table file does not exist: %s',char(QC));
    T = readtable(QC,'VariableNamingRule','preserve');
else
    T = QC;
end
assert(istable(T) && height(T)>0, 'QC must be a nonempty table.');
required = {'subject','session','task','poorly_improved', ...
    'improvement_screen_failed','cicada_outliers','image_keep'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'QC table lacks required identifiers/improvement/decision columns.');
assert(ismember('BOLDfreq',T.Properties.VariableNames) && ...
    ismember('Highfreq',T.Properties.VariableNames), ...
    'Expected original Group spectral columns.');

n = height(T);
subjects = strip(string(T.subject));
sessions = strip(string(T.session));
tasks = strip(string(T.task));
assert(all(strlength(subjects)>0 & strlength(sessions)>0 & ...
    strlength(tasks)>0), 'Blank Group scan identifier.');
assert(numel(unique(tasks)) == 1, ...
    'Do not mix tasks with different Group outlier reference cohorts.');
subjects = regexprep(subjects,'^sub-','');
sessions = regexprep(sessions,'^ses-','');
ids = "sub-" + subjects + "/ses-" + sessions + "/" + tasks;
assert(numel(unique(ids)) == n, 'Duplicate Group acquisition keys.');

poor = local_bool(T.poorly_improved,'poorly_improved');
fail = local_bool(T.improvement_screen_failed,'improvement_screen_failed');
if any(fail & ~poor)
    error('CICADA:ReviewRefresh:Screen', ...
        'An improvement_screen_failed row has poorly_improved=false.');
end

% Original classifier accepts one logical cell per successfully processed
% row. Group task-event mode is cohort-wide in the legacy implementation.
taskCells = num2cell(repmat(cfg.taskEventsPresent,1,n));
[F,ratio] = cicada_group_classify_outliers(T, taskCells, ...
    num2cell(poor.'),num2cell(fail.'));
current = logical(F.cicada_outliers(:));
assert(numel(current)==n, 'Incorrect classifier return size.');

% The source table is never modified. The refreshed table is separate.
Q = T;
Q.boldfreq_highfreq_ratio = ratio(:);
fn = fieldnames(F);
for j=1:numel(fn)
    col = F.(fn{j});
    assert(numel(col)==n, 'Incorrect flag size: %s',fn{j});
    Q.(fn{j}) = logical(col(:));
end
Q.image_keep = ~current;

original = local_bool(T.cicada_outliers,'cicada_outliers');
originalKeep = local_bool(T.image_keep,'image_keep');
comparison = struct( ...
    'SavedOutlierMismatches',nnz(original ~= current), ...
    'SavedKeepMismatches',nnz(originalKeep ~= ~current), ...
    'SavedCohortFormulaMatches', ...
        isequal(original,current) && isequal(originalKeep,~current));

if isfield(cfg,'everFlaggedKeys')
    ever = local_history(cfg.everFlaggedKeys, 'everFlaggedKeys');
else
    ever = strings(0,1);
end
if isfield(cfg,'reviewedKeys')
    reviewed = local_history(cfg.reviewedKeys, 'reviewedKeys');
else
    reviewed = strings(0,1);
end
% Voluntary human review is separate from automatic outlier history.
% It must not contaminate the 'ever automatically flagged' denominator.
assert(all(ismember(reviewed,ids)), ...
    'reviewedKeys must identify acquisitions in this frozen cohort.');

isNew = current & ~ismember(ids,ever);
isUnreviewed = current & ~ismember(ids,reviewed);
Q.review_scan_key = ids;
Q.review_newly_flagged = isNew;
Q.review_currently_flagged_unreviewed = isUnreviewed;
Q.review_flagged_previously_reviewed = current & ismember(ids,reviewed);
Q.review_reason_codes = local_reasons(F,n);

R = struct();
R.ReadOnly = true;
R.InferentialDOFEstimated = false;
R.IncludesNewPerScanProcessing = false;
R.Keys = ids;
R.QCTable = Q;
R.SavedParity = comparison;
R.Summary = struct('QCProcessed',n, 'CurrentOutliers',nnz(current), ...
    'CurrentKept',nnz(~current), ...
    'NewOutliersNotSeenBefore',nnz(isNew), ...
    'CurrentOutliersAwaitingReview',nnz(isUnreviewed), ...
    'NoNewOutliers',~any(isNew), ...
    'FlagReviewCoverageSatisfied',~any(isNew) && ~any(isUnreviewed), ...
    'ReviewConverged',~any(isNew) && ~any(isUnreviewed), ...
    'ReviewConvergenceScope', ...
        'Automatic flag review-history coverage only; not Manual execution, deferrals, or analysis eligibility');
R.PendingReview = Q(isUnreviewed,:);
R.EverFlaggedKeysNext = unique([ever;ids(current)],'stable');
R.ReviewedKeys = reviewed;
R.TaskEventsPresent = cfg.taskEventsPresent;
end

function b=local_bool(v,nm)
if islogical(v)
    b=v(:);
elseif isnumeric(v)
    assert(all(isfinite(v(:)) & ismember(v(:),[0,1])), ...
        'Invalid numeric boolean column: %s',nm);
    b=logical(v(:));
else
    s=lower(strip(string(v(:))));
    assert(all(ismember(s,["true","false","0","1"])), ...
        'Invalid boolean column: %s',nm);
    b=(s=="true" | s=="1");
end
end

function x=local_history(v,nm)
x=strip(string(v(:)));
assert(all(~ismissing(x) & strlength(x)>0), ...
    'Blank or missing review-history key in %s.',nm);
assert(numel(unique(x))==numel(x), ...
    'Duplicate review-history key in %s.',nm);
end

function reasons=local_reasons(F,n)
% Only the seven current Group exclusion terms, not every warning.
fields={'high_retained_motion','low_gm_jaccard', ...
    'low_GM_NotGM_mean_var_prop','low_power_overlap', ...
    'low_boldfreq_highfreq_ratio','low_ics_labeled_signal', ...
    'improvement_screen_failed'};
reasons=strings(n,1);
for k=1:numel(fields)
    f=fields{k};
    val = F.(f);
    hit = logical(val(:));
    for i=find(hit).'
        if strlength(reasons(i))==0
            reasons(i)=string(f);
        else
            reasons(i)=reasons(i)+"|"+string(f);
        end
    end
end
end
