function [R,producerFiles,groupHash] = cicada_group_review_queue(cfg,verifyContent,scanScope)
% CICADA_GROUP_REVIEW_QUEUE  Non-destructive Group CICADA human-review queue.
%
% R = cicada_group_review_queue(struct( ...
%     'GroupDir', '/path/to/saved/group/output', ...
%     'CicadaRoot', '/path/to/subject-level/cicada', ...
%     'ReviewLogFile', '/path/to/review_log.tsv'));
%
% Only Action='status' is supported. The former Action='launch'
% created/edited a canonical Manual checker before the staged approval
% guards. Use cicada_group_review_workflow Action='review' instead.
%
% This helper DOES NOT run Manual CICADA, refresh Group QC, alter the
% authoritative review log, or infer that a review happened merely because
% IC_manual_checker.csv exists. Original Auto labels are never edited.
% It is intentionally study-agnostic and requires no Brainnetome atlas.
%
% Integrated development helper: real-data review/status validated; protect source identity.

% Optional second argument false is for read-only navigation only.
% All authoritative callers retain the verified default.
if nargin<2, verifyContent=true; end
% Optional scanScope limits subject-level I/O and returned rows, NOT the
% Group/log identity checks. Default status continues to cover the cohort.
if nargin<3, scanScope=[]; end
assert(nargin >= 1 && isstruct(cfg) && isscalar(cfg), ...
    'Pass one scalar configuration struct.');
assert(all(isfield(cfg,{'GroupDir','CicadaRoot'})), ...
    'GroupDir and CicadaRoot are required.');
G = char(string(cfg.GroupDir));
root = char(string(cfg.CicadaRoot));
assert(isfolder(G) && isfolder(root), ...
    'Saved Group output and CICADA subject-level root must exist.');

act = 'status';
if isfield(cfg,'Action') && ~isempty(cfg.Action)
    act = lower(strtrim(char(string(cfg.Action))));
end
assert(strcmp(act,'status'), ...
    ['Legacy queue launch is disabled: it bypassed staged approval. ', ...
     'Use cicada_group_review_workflow Action=review with a review log ', ...
     'and external staging workspace. Queue supports status only.']);

saved = fullfile(G,'group_qc.mat');
assert(isfile(saved), 'Group QC results missing: %s',saved);
S = struct();
[S.Group_QC,~,groupHash] = cicada_group_load_review_context(saved,verifyContent);
assert(isfield(S,'Group_QC') && isfield(S.Group_QC,'final_qc_table'), ...
    'Saved Group QC lacks its final cohort-level table.');
T = S.Group_QC.final_qc_table;
assert(istable(T) && height(T)>0, 'Invalid saved Group QC cohort.');
needed = {'subject','session','task','cicada_outliers','image_keep'};
assert(all(ismember(needed,T.Properties.VariableNames)), ...
    'Missing required Group QC identifiers/flags.');

sub = regexprep(strip(string(T.subject)),'^sub-','');
ses = regexprep(strip(string(T.session)),'^ses-','');
task = strip(string(T.task));
assert(all(~ismissing(sub) & ~ismissing(ses) & ~ismissing(task) & ...
    strlength(sub)>0 & strlength(ses)>0 & strlength(task)>0), ...
    'Blank Group QC scan identifiers.');
keys = "sub-"+sub+"/ses-"+ses+"/"+task;
assert(numel(unique(keys))==height(T),'Duplicate Group QC scan identity.');
flagged = local_binary(T.cicada_outliers,'cicada_outliers');
kept = local_binary(T.image_keep,'image_keep');
assert(isequal(kept,~flagged), ...
    'Saved image_keep disagrees with saved CICADA outlier flags.');

% Optional second output: scan-aligned producer paths from this same MAT read.
% Avoid reloading the entire Group_QC struct in callers. The compact context is content-keyed.
producerFiles=strings(height(T),1);
if isfield(S.Group_QC,'Provenance') && ...
        isfield(S.Group_QC.Provenance,'Runs')
    P = S.Group_QC.Provenance.Runs;
    assert(numel(P)==height(T), ...
        'Group QC provenance run count differs from cohort table.');
    for i=1:height(T)
        provenanceKey = "sub-"+regexprep(string(P(i).Subject),'^sub-','') + ...
            "/ses-"+regexprep(string(P(i).Session),'^ses-','') + ...
            "/"+string(P(i).Task);
        assert(provenanceKey==keys(i), ...
            'Provenance/Group table scan-order mismatch at row %d.',i);
        if isfield(P,'ICSelectionFile') && ~isempty(P(i).ICSelectionFile)
            value=string(P(i).ICSelectionFile);
            assert(isscalar(value),'Non-scalar producer selection path.');
            producerFiles(i)=value;
        end
    end
end

reasonFields = { ...
    'high_retained_motion', 'low_gm_jaccard', ...
    'low_GM_NotGM_mean_var_prop', 'low_power_overlap', ...
    'low_boldfreq_highfreq_ratio', 'low_ics_labeled_signal', ...
    'improvement_screen_failed'};
reasons = strings(height(T),1);
for j=1:numel(reasonFields)
    field = reasonFields{j};
    if ismember(field,T.Properties.VariableNames)
        mask=local_binary(T.(field),field);
        if isfield(S.Group_QC,field)
            savedMask=local_binary(S.Group_QC.(field),field);
            assert(isequal(mask,savedMask), ...
                'Outlier flag %s differs between Group QC table and MAT.',field);
        end
    elseif isfield(S.Group_QC,field)
        % Older Group QC CSVs omit some flags (notably spectral ratio),
        % though the exact flag was saved in group_qc.mat.
        mask=local_binary(S.Group_QC.(field),field);
    else
        continue;
    end
    assert(numel(mask)==height(T), ...
        'Outlier flag %s has wrong scan count.',field);
    for k=find(mask(:)).'
        if strlength(reasons(k))==0
            reasons(k)=string(field);
        else
            reasons(k)=reasons(k)+"|"+string(field);
        end
    end
end

% Never present a known exclusion as reason-free when legacy products
% lack individual flag fields. This is missing evidence, not a new flag.
reasons(flagged & strlength(reasons)==0)="reason_unavailable_in_saved_qc";

logStatus = repmat("not_recorded",height(T),1);
recordedSource = repmat("",height(T),1);
if isfield(cfg,'ReviewLogFile') && ~isempty(cfg.ReviewLogFile)
    path = char(string(cfg.ReviewLogFile));
    assert(isfile(path),'Review log does not exist: %s',path);
    L = readtable(path,'FileType','text','Delimiter','\t', ...
        'TextType','string');
    assert(all(ismember({'scan_key','review_status'}, ...
        L.Properties.VariableNames)), ...
        'Review log requires scan_key and review_status.');
    loggedKeys = strip(string(L.scan_key));
    assert(numel(unique(loggedKeys))==height(L), ...
        'Duplicate scan keys in review log.');
    [found,where] = ismember(keys,loggedKeys);
    if any(found)
        logStatus(found) = strip(string(L.review_status(where(found))));
        if ismember('final_source_stage',L.Properties.VariableNames)
            recordedSource(found) = strip(string(L.final_source_stage(where(found))));
        end
    end
end
logStatus=lower(strip(logStatus));
logStatus(ismissing(logStatus) | strlength(logStatus)==0)="pending";
% Completion semantics are a release invariant, not a caller override.
% A deferred/unresolved review and a completed Manual execution are not
% interchangeable, and a pending decision cannot be marked completed.
assert(~isfield(cfg,'CompletedStatuses') || isempty(cfg.CompletedStatuses), ...
    'CompletedStatuses overrides are unsafe; use canonical review statuses.');
completedStatuses = ["reviewed","completed","complete", ...
    "auto_accepted","manual_applied","reviewed_auto_accepted", ...
    "reviewed_manual_applied","reviewed_manual_pending"];
allowedStatuses=[completedStatuses,"reviewed_unresolved", ...
    "pending","not_recorded","missing"];
assert(all(ismember(logStatus,allowedStatuses)), ...
    'Unknown review status in authoritative log; refusing silent completion.');
reviewComplete = ismember(logStatus,completedStatuses);
reviewUnresolved = logStatus=="reviewed_unresolved";

if ~isempty(scanScope)
    requested=string(scanScope(:));
    assert(all(~ismissing(requested) & strlength(requested)>0) && ...
        numel(unique(requested))==numel(requested), 'Invalid review scan scope.');
    [found,ix]=ismember(requested,keys);
    assert(all(found),'Requested review scan missing from frozen Group QC.');
    T=T(ix,:); keys=keys(ix); sub=sub(ix); ses=ses(ix); task=task(ix);
    flagged=flagged(ix); kept=kept(ix); reasons=reasons(ix);
    logStatus=logStatus(ix); recordedSource=recordedSource(ix);
    reviewComplete=reviewComplete(ix); reviewUnresolved=reviewUnresolved(ix);
    producerFiles=producerFiles(ix);
end
n=height(T);
taskDirs=strings(n,1);
manualState=repmat("not_prepared",n,1);
changeCount=nan(n,1);
changedIDs=strings(n,1);
manualArtifacts=repmat(false,n,1);
checkerErrors=strings(n,1);
for i=1:n
    taskDirs(i)=string(fullfile(root,char("sub-"+sub(i)), ...
        char("ses-"+ses(i)),char(task(i))));
    autoCSV=fullfile(char(taskDirs(i)), ...
        'ic_auto_selection','IC_auto_checker.csv');
    manualCSV=fullfile(char(taskDirs(i)), ...
        'ic_auto_selection','IC_manual_checker.csv');
    if ~isfile(autoCSV)
        manualState(i)="missing_auto_checker";
        checkerErrors(i)=string(autoCSV);
        continue;
    end
    if ~isfile(manualCSV)
        continue;
    end
    try
        A=readtable(autoCSV,'TextType','string');
        M=readtable(manualCSV,'TextType','string');
        [ai,al]=local_labels(A,autoCSV);
        [mi,ml]=local_labels(M,manualCSV);
        assert(numel(ai)==numel(mi) && isequal(sort(ai),sort(mi)), ...
            'Manual IC identifiers do not match Auto IC identifiers.');
        [tf,loc]=ismember(ai,mi);
        assert(all(tf), 'Manual IC lookup failed.');
        changed=al~=ml(loc);
        changeCount(i)=nnz(changed);
        if any(changed)
            changedIDs(i)=strjoin(string(ai(changed)),',');
            manualState(i)="labels_changed";
        else
            manualState(i)="labels_unchanged";
        end
        manualSelection=fullfile(char(taskDirs(i)),'ic_manual_selection');
        cleaned=fullfile(char(taskDirs(i)),'cleaned');
        bolds=cicada_find_files(fullfile(cleaned,'*CICADA*manual*.nii.gz'));
        manualArtifacts(i)=numel(bolds)==1 && ...
            isfile(fullfile(manualSelection,'manual_noise_dist_ICs.csv')) && ...
            isfile(fullfile(manualSelection,'compare_manual_cleaning.csv'));
    catch ME
        manualState(i)="invalid_checker";
        checkerErrors(i)=string(ME.message);
    end
end

Q=table(keys,flagged,kept,reasons,logStatus,reviewComplete, ...
    recordedSource,manualState,changeCount,changedIDs,manualArtifacts, ...
    checkerErrors,taskDirs, ...
    'VariableNames',{'scan_key','cicada_outlier','image_keep', ...
    'outlier_reasons','review_status','review_complete', ...
    'recorded_source','manual_checker_state','changed_ic_count', ...
    'changed_ic_ids','manual_artifacts_present','checker_error', ...
    'task_directory'});
Q.review_unresolved=reviewUnresolved;
Q.review_needed=flagged & ~reviewComplete & ~reviewUnresolved;
Q.manual_execution_pending=logStatus=="reviewed_manual_pending";
Q.review_action_required=Q.review_needed | Q.manual_execution_pending | ...
    Q.review_unresolved;

R=struct();
R.ReadOnly=true;
R.ScopeIsFullCohort=isempty(scanScope);
R.GroupDir=G;
R.CicadaRoot=root;
R.Queue=Q;
R.Flagged=Q(flagged,:);
R.Pending=Q(Q.review_needed,:);
R.PendingAction=Q(Q.review_action_required,:);
R.Summary=struct( ...
    'GroupProcessed',n, ...
    'Outliers',nnz(flagged), ...
    'PreviouslyReviewedOutliers',nnz(flagged & reviewComplete), ...
    'FlaggedAwaitingReview',nnz(Q.review_needed), ...
    'ManualExecutionPending',nnz(Q.manual_execution_pending), ...
    'FlaggedUnresolved',nnz(flagged & Q.review_unresolved), ...
    'UnresolvedReviewsAllScans',nnz(Q.review_unresolved), ...
    'ActionRequired',nnz(Q.review_action_required), ...
    'FlaggedWithChangedManualLabels',nnz(flagged & changeCount>0), ...
    'InvalidFlaggedCheckers',nnz(flagged & ...
        ismember(manualState,["invalid_checker","missing_auto_checker"])));

fprintf('Group IC review: %d QC scans | %d flagged | %d awaiting recorded review.\n', ...
    n,R.Summary.Outliers,R.Summary.FlaggedAwaitingReview);
end

function v=local_binary(x,name)
if islogical(x)
    v=x(:);
elseif isnumeric(x)
    assert(all(isfinite(x(:)) & ismember(x(:),[0 1])), ...
        'Invalid Boolean values in %s.',name);
    v=logical(x(:));
else
    s=lower(strip(string(x(:))));
    assert(all(ismember(s,["true","false","0","1"])), ...
        'Invalid Boolean values in %s.',name);
    v=(s=="true" | s=="1");
end
end

function [id,label]=local_labels(T,path)
assert(all(ismember({'PotentialICs','SignalLabel'}, ...
    T.Properties.VariableNames)), ...
    'Missing PotentialICs/SignalLabel in %s',path);
id=str2double(string(T.PotentialICs));
label=str2double(string(T.SignalLabel));
assert(~isempty(id) && numel(id)==numel(label) && ...
    all(isfinite(id)) && all(id==fix(id)) && ...
    isequal(sort(id(:)),(1:numel(id))') && ...
    all(ismember(label,[0 1])), ...
    'Invalid component identifiers or binary labels: %s',path);
id=id(:);
label=label(:);
end
