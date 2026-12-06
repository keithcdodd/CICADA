function R = cicada_group_qc_refresh(cfg)
% CICADA_GROUP_QC_REFRESH  Incremental, QC-only Group CICADA review refresh.
% DEVELOPMENT v0.1. Never edits the previous Group output or subject outputs.
%
% Required cfg: PreviousGroupDir, CicadaRoot, ReviewLogFile.
% Optional: Action='preview' (default) | 'run'; ConfirmRun=true for run;
%           OutputRoot (default: parent Group output root); OutputName;
%           BidsRoot; TaskEventFiles (full frozen cohort, ordered);
%           EnforceManualEvent=true (default); ReferenceCacheDir (optional).
% The parent temporal recipe is frozen. Do not rerun the task advisor on
% the changed subset or interpret a subset assessment as a cohort decision.
%
% Key contract: Group CICADA processes ONLY changed scans with the ORIGINAL
% full-cohort correlation sampling count. The six raw per-scan tables are
% merged into the frozen roster, then cohort-relative outliers are recomputed
% with the existing CICADA classifier. No Group ICA, full-cohort NIfTI tree,
% or Group mask products are created by this QC-only refresh.
%
% Assurances: prior QC record checksum + selected IC-list SHA-256 on all
% unchanged scans. Historical original/preprocessed large-image bytes are
% NOT rehashed in this fast mode; immutable prior-source inputs are assumed.
% Unexpected IC changes stop before processing. New Manual output is checked
% against an explicit verified execution event (including cleaned BOLD hash).
% Do not use this lightweight path when source imaging, QC dependencies,
% temporal recipe, or cohort membership changed beyond reviewed IC updates.

assert(nargin==1 && isstruct(cfg) && isscalar(cfg), ...
    'Pass a scalar configuration struct.');
for name={'PreviousGroupDir','CicadaRoot','ReviewLogFile'}
    assert(isfield(cfg,name{1}) && strlength(string(cfg.(name{1})))>0, ...
        'Missing required cfg.%s',name{1});
end
prev=char(string(cfg.PreviousGroupDir));
root=char(string(cfg.CicadaRoot));
logPath=char(string(cfg.ReviewLogFile));
assert(isfile(fullfile(prev,'group_qc.mat')) && ...
    isfile(fullfile(prev,'qc_data.mat')) && ...
    isfile(fullfile(prev,'qc_corrs_data.mat')), ...
    'Previous Group QC MAT files are incomplete.');
assert(isfolder(root) && isfile(logPath), ...
    'CICADA root or review log missing.');
action='preview';
if isfield(cfg,'Action') && ~isempty(cfg.Action)
    action=lower(char(string(cfg.Action)));
end
assert(ismember(action,{'preview','run'}), ...
    'Action must be preview or run.');
if isfield(cfg,'OutputRoot') && ~isempty(cfg.OutputRoot)
    groupRoot=char(string(cfg.OutputRoot));
else
    groupRoot=fileparts(fileparts(prev));
end
assert(isfolder(groupRoot),'Group output root missing.');
assert(exist('cicada_group_outlier_review_refresh','file')==2, ...
    'Install existing Group outlier classifier/refresher on MATLAB path.');
assert(exist('cicada_task_glm_sha256','file')==2, ...
    'CICADA SHA-256 helper is not on MATLAB path.');

parentGroupHash="";
if strcmp(action,'run')
    parentGroupHash=string(cicada_task_glm_sha256(fullfile(prev,'group_qc.mat')));
end
P0=load(fullfile(prev,'group_qc.mat'),'Group_QC');
assert(isfield(P0,'Group_QC'),'Previous group_qc.mat is malformed.');
Old=P0.Group_QC;
assert(isfield(Old,'Provenance') && isfield(Old.Provenance,'Runs') && ...
    isfield(Old.Provenance,'Configuration') && ...
    isfield(Old,'final_qc_table'), ...
    'Previous Group output lacks necessary provenance.');
oldTable=Old.final_qc_table;
keys=local_keys(oldTable);
n=numel(keys);
assert(n>0 && numel(unique(keys))==n, ...
    'Previous QC cohort has invalid/duplicate identities.');
runPrev=Old.Provenance.Runs;
assert(numel(runPrev)==n,'Previous provenance and QC roster differ.');
for i=1:n
    assert(local_run_key(runPrev(i))==keys(i), ...
        'Previous QC/provenance mismatch, row %d.',i);
end
assert(ismember('manually_adjusted',oldTable.Properties.VariableNames), ...
    'Previous Group QC lacks selected Auto/Manual source stage.');
wasManual=local_bool(oldTable.manually_adjusted);
assert(numel(wasManual)==n,'Invalid previous Manual selector.');
C=Old.Provenance.Configuration;
needed={'TaskName','InputFileTag','ComparisonTag', ...
    'SmoothingFWHMmm','VoxelwiseScalingEnabled'};
assert(all(isfield(C,needed)), ...
    'Original Group recipe is incomplete.');
task=string(C.TaskName);
assert(numel(unique(string(oldTable.task)))==1 && ...
    all(string(oldTable.task)==task), ...
    'Frozen cohort is not one Group task.');
assert(isfield(Old,'temporal_cleanup_mode') && ...
    isfield(Old,'temporal_detrend_degree') && ...
    isfield(Old,'temporal_requested_fpass_hz'), ...
    'Saved Group temporal recipe is incomplete.');
assert(strcmp(char(string(Old.temporal_cleanup_mode)),'matched'), ...
    'Development v0.1 supports matched cleanup only.');

% Guard recurrent QC-only refreshes against changed implementation code.
% Initial full Group QC is checked against its per-scan dependency receipts.
codeNames={'cicada_get_qc','CICADA_fileQC','grab_corr_sampling', ...
    'cicada_locate_support_products','make_constrained_funcmask', ...
    'cicada_group_scan_qc_dependencies', ...
    'cicada_group_gzip_payload_sha256', ...
    'cicada_group_classify_outliers'};
codePaths=strings(numel(codeNames),1);
codeSHA=strings(numel(codeNames),1);
for j=1:numel(codeNames)
    codePaths(j)=string(which(codeNames{j}));
    if strlength(codePaths(j))>0
        assert(isfile(char(codePaths(j))), ...
            'QC dependency is not a readable MATLAB file: %s',codeNames{j});
        codeSHA(j)=string(cicada_task_glm_sha256(char(codePaths(j))));
    else
        codeSHA(j)="<ABSENT>";
    end
end
if isfield(Old.Provenance,'Refresh') && ...
        isfield(Old.Provenance.Refresh,'QCCodeSHA256')
    assert(isequal(string(Old.Provenance.Refresh.QCCodeSHA256(:)),codeSHA), ...
        'QC implementation changed since previous incremental refresh.');
end

L=readtable(logPath,'FileType','text','Delimiter','\t','TextType','string');
assert(all(ismember({'scan_key','review_status','final_source_stage'}, ...
    L.Properties.VariableNames)), ...
    'Human review log lacks required columns.');
logKeys=string(L.scan_key);
assert(numel(unique(logKeys))==height(L),'Duplicate review log identities.');
[hasLog,logIx]=ismember(keys,logKeys);
assert(all(hasLog),'Every frozen acquisition requires a review log row.');
status=lower(strip(string(L.review_status(logIx))));
source=lower(strip(string(L.final_source_stage(logIx))));
status(ismissing(status))="pending";
source(ismissing(source))="";
assert(~any(status=="reviewed_manual_pending"), ...
    'Manual changes are still awaiting verified processing.');
nowManual=wasManual;
manualApplied=status=="reviewed_manual_applied";
autoAccepted=status=="reviewed_auto_accepted" | ...
    status=="auto_accepted";
assert(all(source(manualApplied)=="manual"), ...
    'Manual-applied review rows lack final Manual source.');
assert(~any(autoAccepted & source=="manual"), ...
    'Auto-accepted review conflicts with Manual final source.');
nowManual(manualApplied)=true;
nowManual(autoAccepted)=false;

% Compare selected IC-list contents against the source QC checkpoint.
% This examines small files and local cache records, NOT 55 large 4D BOLDs.
changed=false(n,1); changeReason=strings(n,1);
selectedSHA=strings(n,1);
selectedFiles=strings(n,1);
manualCheckerSHA=strings(n,1);
for i=1:n
    parts=local_parts(keys(i));
    scan=fullfile(root,char("sub-"+parts(1)), ...
        char("ses-"+parts(2)),char(parts(3)));
    assert(isfolder(scan),'Missing CICADA scan: %s',scan);
    if nowManual(i)
        sourceFile=fullfile(scan,'ic_manual_selection', ...
            'manual_noise_dist_ICs.csv');
    else
        sourceFile=fullfile(scan,'ic_auto_selection', ...
            'auto_noise_dist_ICs.csv');
    end
    assert(isfile(sourceFile),'Missing selected IC list: %s',sourceFile);
    selectedFiles(i)=string(sourceFile);
    selectedSHA(i)=string(cicada_task_glm_sha256(sourceFile));
    previousSHA=local_previous_ic_sha(prev,Old,keys(i),i);
    stageChanged=wasManual(i)~=nowManual(i);
    contentChanged=~strcmpi(char(previousSHA),char(selectedSHA(i)));
    changed(i)=stageChanged || contentChanged;
    if stageChanged
        changeReason(i)="selected Auto/Manual source changed";
    elseif contentChanged
        changeReason(i)="selected IC-list content changed";
    else
        changeReason(i)="verified unchanged selected ICs";
    end
    if changed(i)
        assert(nowManual(i) && manualApplied(i), ...
            ['Changed selected ICs lack verified Manual review at %s. ', ...
             'Unreviewed Auto changes cannot be reused.'],char(keys(i)));
        assert(isfile(fullfile(scan,'ic_manual_selection', ...
            'DecisionVariables_Manual.mat')), ...
            'Missing Manual decision provenance at %s.',char(keys(i)));
        checker=fullfile(scan,'ic_auto_selection','IC_manual_checker.csv');
        assert(isfile(checker),'Missing human-approved checker: %s',checker);
        manualCheckerSHA(i)=string(cicada_task_glm_sha256(checker));
        local_manual_attestation(cfg,keys(i),scan,manualCheckerSHA(i));
    end
end

% A previous QC-only refresh stores small IC hashes; a full Group output
% provides hashes inside its producer-generated per_scan_qc_cache records.
assert(~any(status=="reviewed_manual_pending"),'Unfinished Manual review.');
logHashBefore=string(cicada_task_glm_sha256(logPath));
oldFlag=local_bool(oldTable.cicada_outliers);
assert(numel(oldFlag)==n,'Invalid old outlier flags.');
if isfield(Old.Provenance,'Refresh') && ...
        isfield(Old.Provenance.Refresh,'EverFlaggedKeys')
    ever=string(Old.Provenance.Refresh.EverFlaggedKeys(:));
else
    ever=keys(oldFlag);
end
% Reviewed history includes a documented deferral for determining whether
% a flag has already been seen; it is NOT a completed classification.
% Expose deferred cases separately rather than hiding them in counts.
doneStatuses=["reviewed_manual_applied","reviewed_auto_accepted", ...
    "reviewed_unresolved","reviewed","completed","complete", ...
    "auto_accepted","manual_applied"];
reviewed=keys(ismember(status,doneStatuses));
deferred=keys(status=="reviewed_unresolved");
ever=unique([ever;keys(oldFlag)],'stable');
% Reviewed keys may include explicitly authorized unflagged acquisitions.
% They are NOT automatically inserted into ever-flagged history.

if isfield(cfg,'TaskEventFiles') && ~isempty(cfg.TaskEventFiles)
    events=cellstr(string(cfg.TaskEventFiles(:)));
    assert(numel(events)==n,'TaskEventFiles must follow full frozen roster.');
else
    assert(strcmpi(char(task),'rest'), ...
        'Task events must be supplied explicitly for non-rest acquisitions.');
    events=repmat({''},n,1);
end
eventPresent=~cellfun(@isempty,events);
assert(all(eventPresent==eventPresent(1)), ...
    'Mixed task-event availability is unsupported in v0.1.');
if any(eventPresent)
    assert(all(cellfun(@isfile,events)), ...
        'One or more task event files are missing.');
end

% Before touching any data, demand exact parity between the currently
% installed outlier classifier and the immutable original cohort result.
% Otherwise even unchanged scans could be reclassified for code reasons.
parity=cicada_group_outlier_review_refresh(oldTable,struct( ...
    'taskEventsPresent',logical(eventPresent(1)), ...
    'everFlaggedKeys',ever,'reviewedKeys',reviewed));
assert(parity.SavedParity.SavedCohortFormulaMatches, ...
    ['Current CICADA outlier classifier does not reproduce the saved ', ...
     'reference cohort. Stop before incremental processing.']);

if isfield(cfg,'OutputName') && ~isempty(cfg.OutputName)
    name=char(string(cfg.OutputName));
else
    name=['CICADA_QC_REFRESH_',datestr(now,'yyyymmdd_HHMMSSFFF')];
end
assert(~isempty(regexp(name,'^[A-Za-z0-9_-]+$','once')), ...
    'Unsafe output name.');
output=fullfile(groupRoot,char(task),name);
subsetName=[name '_changed_scan_processing'];
subsetDir=fullfile(groupRoot,char(task),subsetName);
assert(~isfolder(output) && ~isfolder(subsetDir), ...
    'Refresh output or changed-scan staging directory already exists.');

R=struct('Schema','cicada_group_qc_refresh_v01', ...
    'Action',string(action),'PreviousGroupDir',string(prev), ...
    'OutputDir',string(output),'ChangedGroupDir',string(subsetDir), ...
    'Keys',keys,'ChangedKeys',keys(changed), ...
    'ChangedCount',nnz(changed),'ReusedCount',nnz(~changed), ...
    'ChangeReasons',changeReason,'SelectedManual',nowManual, ...
    'WouldProcess',changed,'Completed',false);
fprintf('\nGroup QC refresh PREVIEW: %d total | %d changed | %d reused\n', ...
    n,R.ChangedCount,R.ReusedCount);
for i=find(changed).'
    fprintf('  RECOMPUTE %s (%s)\n',char(keys(i)),char(changeReason(i)));
end
if strcmp(action,'preview')
    fprintf('  Preview only. No processing or files written.\n');
    return
end
if ~any(changed)
    fprintf('  No changed scans: previous Group QC remains current. No files written.\n');
    return
end
assert(isfield(cfg,'ConfirmRun') && isequal(cfg.ConfirmRun,true), ...
    'Set ConfirmRun=true after inspecting the preview.');
assert(exist('cicada_group_qc','file')==2 && ...
    nargin('cicada_group_qc')>=27, ...
    'QC refresh requires current Group CICADA with task-advisor options.');
referenceCacheDir='';
if isfield(cfg,'ReferenceCacheDir') && ~isempty(cfg.ReferenceCacheDir)
    referenceCacheDir=char(string(cfg.ReferenceCacheDir));
end
assert(isfolder(fullfile(groupRoot,char(task))), ...
    'Task-level Group output directory missing.');

% Process ONLY changed acquisitions using the original full-cohort QC
% sampled-correlation count. This creates an isolated 2-scan Group QC run,
% NOT a new Group decomposition or a replacement 57-scan image tree.
if any(changed)
    ids=find(changed);
    sub=cell(numel(ids),1); ses=sub; exclusions=sub; adjustments=sub;
    for k=1:numel(ids)
        parts=local_parts(keys(ids(k)));
        sub{k}=char(parts(1)); ses{k}=char(parts(2));
        exclusions{k}='0';
        adjustments{k}=char(string(double(nowManual(ids(k)))));
    end
    if isfield(cfg,'BidsRoot') && ~isempty(cfg.BidsRoot)
        bidsRoot=char(string(cfg.BidsRoot));
    else
        bidsRoot=fileparts(fileparts(root));
    end
    args=cicada_group_refresh_producer_args({root,groupRoot,char(task),subsetName, ...
        char(string(C.InputFileTag)),double(C.VoxelwiseScalingEnabled), ...
        double(C.SmoothingFWHMmm),Old.temporal_requested_fpass_hz, ...
        double(Old.temporal_detrend_degree),false,sub,ses, ...
        exclusions,adjustments,char(string(C.ComparisonTag)), ...
        events(ids),cicada_group_refresh_subject_metadata(Old,sub), ...
        char(string(Old.temporal_cleanup_mode)), ...
        bidsRoot,false,true,'',referenceCacheDir,n});
    cicada_group_qc(args{:});
    assert(isfile(fullfile(subsetDir,'group_qc.mat')) && ...
        isfile(fullfile(subsetDir,'qc_data.mat')) && ...
        isfile(fullfile(subsetDir,'qc_corrs_data.mat')), ...
        'Changed-scan Group QC did not finish. Preserving diagnostics.');
    subset=load(fullfile(subsetDir,'group_qc.mat'),'Group_QC');
    assert(isequal(local_keys(subset.Group_QC.final_qc_table),keys(ids)), ...
        'Changed-scan output has incorrect identities or ordering.');
else
    subset=struct('Group_QC',struct('Provenance', ...
        struct('Runs',struct([]))));
end

assert(parentGroupHash==string(cicada_task_glm_sha256(fullfile(prev,'group_qc.mat'))), ...
    'Parent Group QC changed during refresh; reconcile before merging.');
% Reject changes to approved IC inputs or review decisions during the
% changed-scan computation. This guards concurrent human editing.
assert(strcmpi(char(logHashBefore), ...
    cicada_task_glm_sha256(logPath)), ...
    'Human review log changed during refresh; reconcile before merging.');
for i=1:n
    assert(strcmpi(char(selectedSHA(i)), ...
        cicada_task_glm_sha256(char(selectedFiles(i)))), ...
        'IC selection changed during refresh: %s',char(keys(i)));
end

% Reconstruct all six raw QC tables. Unchanged rows are preserved EXACTLY.
oldScalar=load(fullfile(prev,'qc_data.mat'));
oldCorr=load(fullfile(prev,'qc_corrs_data.mat'));
if any(changed)
    updScalar=load(fullfile(subsetDir,'qc_data.mat'));
    updCorr=load(fullfile(subsetDir,'qc_corrs_data.mat'));
else
    updScalar=struct(); updCorr=struct();
end
names={'group_qc_table','group_compare_qc_table', ...
    'group_orig_qc_table','group_qc_corrs_table', ...
    'group_compare_qc_corrs_table','group_orig_qc_corrs_table'};
newScalar=struct(); newCorr=struct();
for j=1:numel(names)
    var=names{j};
    if j<=3
        assert(isfield(oldScalar,var),'Missing old stage %s.',var);
        a=oldScalar.(var);
        if any(changed), b=updScalar.(var); else, b=a([],:); end
        z=local_merge_scalar(a,b,keys,changed);
        newScalar.(var)=z;
    else
        assert(isfield(oldCorr,var),'Missing old correlation %s.',var);
        a=oldCorr.(var);
        if any(changed), b=updCorr.(var); else, b=a([],:); end
        z=local_merge_corr(a,b,keys,changed);
        newCorr.(var)=z;
    end
end

% Update intrinsic columns in the parent final table, leaving unaffected
% demographics and metadata intact. Reclassify ALL scans against all 57.
final=oldTable;
rawClean=newScalar.group_qc_table;
for i=find(changed).'
    for j=1:numel(rawClean.Properties.VariableNames)
        field=rawClean.Properties.VariableNames{j};
        assert(ismember(field,final.Properties.VariableNames), ...
            'New raw QC field absent from original final table: %s',field);
        value=rawClean.(field);
        target=final.(field);
        target(i,:)=value(i,:);
        final.(field)=target;
    end
end
% Improvement-screen inputs are computed during Group scan processing and
% added to the FINAL table, not necessarily the raw per-scan QC table.
% They must come from the newly selected Manual processing for each changed
% scan; preserving old Auto screening would misclassify the new cohort.
if any(changed)
    updatedFinal=subset.Group_QC.final_qc_table;
    for flagName={'poorly_improved','improvement_screen_failed'}
        field=flagName{1};
        assert(ismember(field,updatedFinal.Properties.VariableNames) && ...
            ismember(field,final.Properties.VariableNames), ...
            'Missing required changed-scan improvement screen: %s',field);
        oldValues=final.(field);
        newValues=updatedFinal.(field);
        oldValues(changed,:)=newValues;
        final.(field)=oldValues;
    end
end
cls=cicada_group_outlier_review_refresh(final,struct( ...
    'taskEventsPresent',logical(eventPresent(1)), ...
    'everFlaggedKeys',ever,'reviewedKeys',reviewed));
final=cls.QCTable;
final.liberal_outliers=final.mean_FD>0.55;
final.conservative_outliers=(final.mean_FD>0.25) | ...
    (final.Percent_FD_gt_point2mm>20) | logical(final.AnyFD_gt_5mm);
newFlag=local_bool(final.cicada_outliers);
assert(isequal(local_bool(final.image_keep),~newFlag), ...
    'Classifier and image_keep diverged.');

% Rebuild only those correlation subsets dependent on changed outlier flags.
for j=4:6
    var=names{j};
    allRows=newCorr.(var);
    if height(allRows)>0
        allKeys=local_keys(allRows);
        allRows=allRows(~ismember(allKeys,keys(newFlag)),:);
    end
    newCorr.([var(1:end-6) '_cicada_outliers_removed_table'])=allRows;
end

% QC-only result, intentionally NOT a full Group materialization. No stale
% group mask/MELODIC/manifest objects are inherited from previous output.
Group_QC=struct();
if isfield(Old,'SubjectLevelDataTable')
    Group_QC.SubjectLevelDataTable=Old.SubjectLevelDataTable;
end
Group_QC.final_qc_table=final;
Group_QC.final_qc_corrs_table=newCorr.group_qc_corrs_table;
Group_QC.compare_qc_table=newScalar.group_compare_qc_table;
Group_QC.orig_qc_table=newScalar.group_orig_qc_table;
Group_QC.compare_qc_corrs_table=newCorr.group_compare_qc_corrs_table;
Group_QC.orig_qc_corrs_table=newCorr.group_orig_qc_corrs_table;
Group_QC.cicada_outliers=newFlag;
Group_QC.Images_Used=~newFlag;
Group_QC.liberal_outliers=final.liberal_outliers;
Group_QC.conservative_outliers=final.conservative_outliers;
Group_QC.temporal_cleanup_mode=Old.temporal_cleanup_mode;
Group_QC.temporal_requested_fpass_hz=Old.temporal_requested_fpass_hz;
Group_QC.temporal_detrend_degree=Old.temporal_detrend_degree;
% Provide all cohort-level classifier fields, avoiding stale inherited flags.
for j=1:numel(final.Properties.VariableNames)
    fld=final.Properties.VariableNames{j};
    if startsWith(fld,'low_') || startsWith(fld,'high_') || ...
            any(strcmp(fld,{'poorly_improved','improvement_screen_failed', ...
            'boldfreq_highfreq_ratio'}))
        Group_QC.(fld)=final.(fld);
    end
end
Group_QC.Provenance=struct();
Group_QC.Provenance.Configuration=C;
% Retain the original assessment/selection evidence as historical evidence,
% not a new producer-time attestation for changed acquisitions. The original
% Methods and producer receipts remain at their original paths.
if isfield(Old.Provenance,'HistoricalTaskTemporalAdvisor')
    Group_QC.Provenance.HistoricalTaskTemporalAdvisor= ...
        Old.Provenance.HistoricalTaskTemporalAdvisor;
elseif isfield(Old.Provenance,'TaskTemporalAdvisor')
    Group_QC.Provenance.HistoricalTaskTemporalAdvisor=struct( ...
        'OriginalGroupDir',string(prev), ...
        'OriginalGroupSHA256',parentGroupHash, ...
        'Evidence',Old.Provenance.TaskTemporalAdvisor);
end
Group_QC.Provenance.Runs=runPrev;
if any(changed)
    Group_QC.Provenance.Runs=local_merge_run_provenance( ...
        runPrev,subset.Group_QC.Provenance.Runs,find(changed));
end
for i=1:n
    Group_QC.Provenance.Runs(i).SelectedForGroupICA=logical(~newFlag(i));
    Group_QC.Provenance.Runs(i).RefreshQCReused=logical(~changed(i));
    Group_QC.Provenance.Runs(i).RefreshParentGroupDir=string(prev);
end
Group_QC.Provenance.GroupSelection=struct( ...
    'ProcessedRunCount',n,'SelectedRunCount',nnz(~newFlag), ...
    'ExcludedAfterQCCount',nnz(newFlag), ...
    'OnlyVirtualQCSelection',true);
Group_QC.Provenance.Refresh=struct( ...
    'Schema','cicada_group_qc_refresh_v01', ...
    'PreviousGroupDir',string(prev), ...
    'PreviousGroupSHA256',parentGroupHash, ...
    'ReviewLogSHA256',logHashBefore, ...
    'QCCodePaths',codePaths, ...
    'QCCodeSHA256',codeSHA, ...
    'RecomputedScanCount',nnz(changed), ...
    'ReusedScanCount',nnz(~changed), ...
    'ChangedScanProcessingDir',string(subsetDir), ...
    'OutputDir',string(output), ...
    'TaskTemporalAdvisorReassessed',false, ...
    'ReferenceCacheDirectory',string(referenceCacheDir), ...
    'CompleteGroupImagesMaterialized',false, ...
    'GroupICAPerformed',false, ...
    'GroupMasksUpdated',false, ...
    'SelectedICFile',selectedFiles, ...
    'SelectedICSHA256',selectedSHA, ...
    'EverFlaggedKeys',cls.EverFlaggedKeysNext, ...
    'ReviewedKeys',reviewed, ...
    'DeferredUnresolvedKeys',deferred, ...
    'FlaggedDeferredUnresolvedKeys',deferred(ismember(deferred,keys(newFlag))), ...
    'NewlyFlaggedSincePrevious',keys(~oldFlag & newFlag), ...
    'NeverPreviouslyFlagged',keys(newFlag & ...
        ~ismember(keys,ever)), ...
    'PersistentFlags',keys(oldFlag & newFlag), ...
    'ResolvedFlags',keys(oldFlag & ~newFlag), ...
    'AwaitingReview',keys(newFlag & ~ismember(keys,reviewed)), ...
    'Assurance', ['Prior checkpoint hashes and selected-IC list hashes ', ...
        'verified; unchanged raw image bytes not rehashed in fast mode.']);
Group_QC.Provenance.Outputs=struct( ...
    'GroupQCTable',fullfile(output,'group_qc_table.csv'), ...
    'GroupQCMAT',fullfile(output,'group_qc.mat'), ...
    'RawQCData',fullfile(output,'qc_data.mat'), ...
    'RawQCCorrelations',fullfile(output,'qc_corrs_data.mat'));

% Publish in a new directory, only after successful recomputation + merge.
% No copy or modification of 55 preserved image-products is performed.
assert(~isfolder(output),'Refresh destination appeared during processing.');
staging=tempname(fileparts(output));
[ok,msg]=mkdir(staging);
assert(ok,'Could not stage refreshed QC: %s',msg);
try
    save(fullfile(staging,'qc_data.mat'),'-struct','newScalar');
    save(fullfile(staging,'qc_corrs_data.mat'),'-struct','newCorr');
    Group_Review_Context=cicada_group_make_review_context(Group_QC);
    save(fullfile(staging,'group_qc.mat'),'Group_QC','Group_Review_Context','-v7.3');
    writetable(final,fullfile(staging,'group_qc_table.csv'));
    writetable(newCorr.group_qc_corrs_table, ...
        fullfile(staging,'group_qc_corrs_table.csv'));
    % Save this iteration's Methods even when no interactive review occurred.
    cicada_group_methods_export_v01(struct('GroupDir',staging, ...
        'ReviewLogFile',char(string(cfg.ReviewLogFile))));
    queue=table(keys,oldFlag,newFlag,changed,nowManual, ...
        changeReason,ismember(keys,reviewed), ...
        newFlag & ~ismember(keys,ever), ...
        newFlag & ~ismember(keys,reviewed), ...
        'VariableNames',{'scan_key','previous_flag','current_flag', ...
        'scan_recomputed','manual_selected','change_reason', ...
        'review_completed','new_ever_flag','needs_review'});
    writetable(queue,fullfile(staging,'review_transitions.tsv'), ...
        'FileType','text','Delimiter','\t');
    [ok,msg]=movefile(staging,output);
    assert(ok,'Could not publish new QC output: %s',msg);
catch ME
    warning('CICADA:Refresh:StagedFailure', ...
        'Refresh failed; preserving staged output at %s.',staging);
    rethrow(ME)
end
R.Completed=true;
R.OutputDir=string(output);
R.NewFlaggedKeys=keys(~oldFlag & newFlag);
R.PendingReviewKeys=keys(newFlag & ~ismember(keys,reviewed));
R.DeferredUnresolvedKeys=deferred;
R.FlaggedDeferredUnresolvedKeys=deferred(ismember(deferred,keys(newFlag)));
R.CurrentFlaggedCount=nnz(newFlag);
R.SelectedForICA=nnz(~newFlag);
fprintf(['\nQC REFRESH COMPLETE: %d scans | %d recomputed | ', ...
    '%d reused | %d flagged | %d newly flagged | %d awaiting review\n'], ...
    n,R.ChangedCount,R.ReusedCount,R.CurrentFlaggedCount, ...
    numel(R.NewFlaggedKeys),numel(R.PendingReviewKeys));
fprintf('Output: %s\n',output);
end


function runs=local_merge_run_provenance(old,new,changedIndices)
% Development schema may add extra per-run provenance fields between
% iterations. Preserve all original fields and all new producer fields.
assert(numel(new)==numel(changedIndices), ...
    'Changed Group provenance count mismatch.');
names=unique([fieldnames(old);fieldnames(new)],'stable');
oldNames=fieldnames(old);
newNames=fieldnames(new);
for k=1:numel(names)
    f=names{k};
    if ~ismember(f,oldNames)
        for i=1:numel(old)
            old(i).(f)=[];
        end
    end
    if ~ismember(f,newNames)
        for i=1:numel(new)
            new(i).(f)=[];
        end
    end
end
runs=orderfields(old,names);
new=orderfields(new,names);
for k=1:numel(changedIndices)
    runs(changedIndices(k))=new(k);
end
end

function s=local_previous_ic_sha(parent,Old,key,i)
if isfield(Old.Provenance,'Refresh') && ...
        isfield(Old.Provenance.Refresh,'SelectedICSHA256')
    h=string(Old.Provenance.Refresh.SelectedICSHA256);
    assert(numel(h)==numel(Old.Provenance.Runs), ...
        'Previous incremental refresh IC SHA roster invalid.');
    s=h(i); return
end
parts=local_parts(key);
name=sprintf('sub-%s_ses-%s_task-%s',parts(1),parts(2),parts(3));
recordFile=fullfile(parent,'per_scan_qc_cache',[name '.mat']);
shaFile=[recordFile '.sha256'];
assert(isfile(recordFile) && isfile(shaFile), ...
    'Missing original QC record and integrity checksum for %s.',char(key));
assert(strcmpi(cicada_task_glm_sha256(recordFile),strtrim(fileread(shaFile))), ...
    'Original QC record has invalid checksum: %s.',char(key));
Z=load(recordFile,'record');
assert(isfield(Z,'record') && isfield(Z.record,'Dependencies') && ...
    isfield(Z.record.Dependencies,'Paths') && ...
    isfield(Z.record.Dependencies.Paths,'SelectedICFile'), ...
    'Original per-scan QC record missing IC fingerprint.');
assert(strcmp(char(string(Z.record.Dependencies.MATLABVersion)),version), ...
    'MATLAB version differs from previous QC producer.');
local_verify_qc_code(Z.record.Dependencies.Code);
s=string(Z.record.Dependencies.Paths.SelectedICFile.sha256);
assert(strlength(s)==64,'Missing/invalid prior selected IC SHA256.');
end


function local_verify_qc_code(code)
% Compare saved dependency code hashes with today's exact implementations.
% Cached hashes prevent repeatedly hashing the same MATLAB helper 57 times.
persistent pathHashes
if isempty(pathHashes)
    pathHashes=containers.Map('KeyType','char','ValueType','char');
end
names=fieldnames(code);
for j=1:numel(names)
    entry=code.(names{j});
    path=char(string(entry.path));
    expected=char(string(entry.sha256));
    if isempty(path)
        assert(strcmp(expected,'<ABSENT>'), ...
            'Previously absent QC dependency changed: %s',names{j});
        continue
    end
    assert(isfile(path), ...
        'Original QC dependency code file missing: %s',path);
    if ~isKey(pathHashes,path)
        pathHashes(path)=char(cicada_task_glm_sha256(path));
    end
    assert(strcmpi(pathHashes(path),expected), ...
        'QC implementation changed: %s. Full dependency review needed.',path);
end
end

function local_manual_attestation(cfg,key,taskDir,checkerHash)
% Require a signed user review and a verified completed Manual run. This
% reads the existing 4D Manual NIfTI once only when its scan is changed.
if isfield(cfg,'EnforceManualEvent') && ~logical(cfg.EnforceManualEvent)
    error('CICADA:Refresh:ManualSafety', ...
        'Disabling Manual event verification is not supported in v0.1.');
end
base=fullfile(fileparts(char(string(cfg.ReviewLogFile))), ...
    'manual_execution_events');
assert(isfolder(base),'Manual execution audit directory missing.');
E=dir(fullfile(base,'manual_*','execution_verified.json'));
match=false;
cleaned=fullfile(taskDir,'cleaned');
imgs=cicada_find_files(fullfile(cleaned,'*CICADA*manual*.nii.gz'));
assert(numel(imgs)==1,'Expected exactly one verified Manual cleaned BOLD.');
image=fullfile(imgs(1).folder,imgs(1).name);
for k=1:numel(E)
    try
        J=jsondecode(fileread(fullfile(E(k).folder,E(k).name)));
        if string(J.ScanKey)==key && ...
                strcmpi(char(string(J.ApprovedManualSHA256)),char(checkerHash)) && ...
                isfield(J,'ManualCleanedSHA256') && ...
                strcmpi(char(string(J.ManualCleanedSHA256)), ...
                    cicada_task_glm_sha256(image))
            match=true;
            break
        end
    catch
        % Corrupt/unrelated audit entry does not establish identity.
    end
end
assert(match, ...
    'No content-matched verified Manual execution event for %s.',char(key));
end

function T=local_merge_scalar(A,B,keys,changed)
assert(istable(A) && height(A)==numel(keys), ...
    'Previous raw scalar table has wrong length.');
assert(isequal(local_keys(A),keys), ...
    'Previous scalar table identities/order disagree with frozen cohort.');
T=A;
if ~any(changed),return;end
assert(istable(B) && height(B)==nnz(changed) && ...
    isequal(local_keys(B),keys(changed)), ...
    'Changed scalar table identity/order mismatch.');
assert(isequal(A.Properties.VariableNames,B.Properties.VariableNames), ...
    'Changed scalar QC schema differs from previous Group QC.');
T(changed,:)=B;
end

function T=local_merge_corr(A,B,keys,changed)
assert(istable(A),'Previous correlation data are not a table.');
if isempty(A) && height(A)==0
    assert(~any(changed) || height(B)==0, ...
        'Optional correlation stage appeared unexpectedly.');
    T=A;return
end
oldKeys=local_keys(A);
assert(all(ismember(oldKeys,keys)), ...
    'Previous sampled correlation table has unknown scan keys.');
if any(changed)
    assert(istable(B) && ...
        isequal(A.Properties.VariableNames,B.Properties.VariableNames), ...
        'Changed sampled correlation schema differs.');
    newKeys=local_keys(B);
    assert(all(ismember(newKeys,keys(changed))), ...
        'Changed sampled correlation table has unexpected scan.');
else
    newKeys=strings(0,1);
end
T=A([],:);
for i=1:numel(keys)
    if changed(i)
        block=B(newKeys==keys(i),:);
        assert(height(block)>0, ...
            'Missing changed sampled-correlation block: %s.',char(keys(i)));
    else
        block=A(oldKeys==keys(i),:);
    end
    T=[T;block]; %#ok<AGROW>
end
end

function ids=local_keys(T)
assert(istable(T) && all(ismember({'subject','session','task'}, ...
    T.Properties.VariableNames)),'QC table missing BIDS scan identities.');
s=regexprep(strip(string(T.subject)),'^sub-','');
e=regexprep(strip(string(T.session)),'^ses-','');
t=strip(string(T.task));
ids="sub-"+s+"/ses-"+e+"/"+t;
ids=ids(:);
assert(all(~ismissing(ids) & strlength(ids)>0), ...
    'Invalid QC scan identity.');
end

function id=local_run_key(r)
id="sub-"+regexprep(string(r.Subject),'^sub-','')+ ...
    "/ses-"+regexprep(string(r.Session),'^ses-','')+ ...
    "/"+string(r.Task);
end

function p=local_parts(key)
x=regexp(char(key),'^sub-([^/]+)/ses-([^/]+)/(.+)$','tokens','once');
assert(~isempty(x),'Invalid scan identity: %s',char(key));
p=string(x(:));
end

function b=local_bool(v)
if islogical(v)
    b=v(:);
elseif isnumeric(v)
    assert(all(isfinite(v(:)) & ismember(v(:),[0,1])), ...
        'Invalid numeric QC flag.');
    b=logical(v(:));
else
    s=lower(strip(string(v(:))));
    assert(all(ismember(s,["true","false","1","0"])), ...
        'Invalid text QC flag.');
    b=s=="true" | s=="1";
end
end
