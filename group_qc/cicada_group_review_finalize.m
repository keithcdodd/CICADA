function O = cicada_group_review_finalize(cfg)
% CICADA_GROUP_REVIEW_FINALIZE  Explicit, evidence-preserving review sign-off.
% Optional development helper; no image processing and no Auto edits.
%
% Required cfg: GroupDir, CicadaRoot, ReviewLogFile, ScanKeys, ReviewerID.
% Optional ReviewNotes: per-scan notes (blank by default). IC label changes and
% before/after classifications are recorded automatically; notes are not required.
% Default: Action='preview' (read-only). Action='commit' writes backed-up
% authoritative TSV plus an immutable event/snapshot directory.
% Explicit ConfirmManualChanges=true is required to accept any changed labels.
% Optional staged proposal (ONE scan): ProposedCheckerFile and
% ExpectedAutoSHA256, ExpectedGroupSHA256, ExpectedLogSHA256. The staged
% checker is not copied into scan derivatives until explicit commit.
% AcceptAutoWithoutManual=true permits a signed no-change decision even
% if no legacy IC_manual_checker.csv exists. Neither mode runs denoising.
%
% Valid resulting statuses:
%   reviewed_auto_accepted  (no IC label changes)
%   reviewed_manual_pending (changed labels; Manual processing still required)
%
% This is NOT proof that Auto/Manual IC decisions are biologically correct.

required={'GroupDir','CicadaRoot','ReviewLogFile','ScanKeys', ...
          'ReviewerID'};
assert(isstruct(cfg) && isscalar(cfg) && all(isfield(cfg,required)), ...
    'Missing review finalization configuration field.');
act='preview';
if isfield(cfg,'Action') && ~isempty(cfg.Action)
    act=lower(char(string(cfg.Action)));
end
assert(ismember(act,{'preview','commit'}),'Action must be preview or commit.');
keys=strip(string(cfg.ScanKeys(:)));
if isfield(cfg,'ReviewNotes') && ~isempty(cfg.ReviewNotes)
    notes=strip(string(cfg.ReviewNotes(:)));
else
    notes=repmat("",numel(keys),1);
end
notes(ismissing(notes))="";
reviewer=strip(string(cfg.ReviewerID));
assert(~isempty(keys) && numel(keys)==numel(notes) && ...
    numel(unique(keys))==numel(keys) && ...
    all(strlength(keys)>0) && ...
    isscalar(reviewer) && ~ismissing(reviewer) && strlength(reviewer)>0, ...
    'Require unique scan keys, reviewer ID, and matching optional notes.');
assert(~any(contains(notes,char(10)) | contains(notes,char(13)) | contains(notes,char(9))), ...
    'Review notes must be single-line TSV-safe text.');
assert(~contains(reviewer,char(9)) && ~contains(reviewer,char(10)) && ...
    ~contains(reviewer,char(13)),'Reviewer ID must be single-line.');
confirmed=isfield(cfg,'ConfirmManualChanges') && ...
    isequal(cfg.ConfirmManualChanges,true);
acceptWithoutManual=isfield(cfg,'AcceptAutoWithoutManual') && ...
    isequal(cfg.AcceptAutoWithoutManual,true);
proposal='';
if isfield(cfg,'ProposedCheckerFile') && ~isempty(cfg.ProposedCheckerFile)
    proposal=char(string(cfg.ProposedCheckerFile));
    assert(numel(keys)==1 && isfile(proposal), ...
        'A staged checker proposal requires ONE scan and an existing CSV.');
    for requiredHash={'ExpectedAutoSHA256','ExpectedGroupSHA256', ...
            'ExpectedLogSHA256'}
        assert(isfield(cfg,requiredHash{1}) && ...
            strlength(string(cfg.(requiredHash{1})))==64, ...
            'Staged proposal requires source-bound SHA-256: %s',requiredHash{1});
    end
end
% Optional raw-input provenance, supplied by the staged review coordinator.
% Legacy direct finalizer calls (without staged inputs) remain compatible.
reviewInputSource='';
reviewInputFile='';
reviewInputSHA='';
if isfield(cfg,'ReviewInputSource') && ~isempty(cfg.ReviewInputSource)
    assert(~isempty(proposal), ...
        'ReviewInputSource is only valid with a staged checker proposal.');
    reviewInputSource=char(string(cfg.ReviewInputSource));
    assert(ismember(reviewInputSource,{'CSV','FSLeyes'}), ...
        'ReviewInputSource must be CSV or FSLeyes.');
    assert(isfield(cfg,'ReviewInputFile') && ...
        isfield(cfg,'ExpectedReviewInputSHA256'), ...
        'Review input must identify its exact source file and SHA-256.');
    reviewInputFile=char(string(cfg.ReviewInputFile));
    reviewInputSHA=lower(char(string(cfg.ExpectedReviewInputSHA256)));
    assert(isfile(reviewInputFile) && ...
        ~isempty(regexp(reviewInputSHA,'^[a-f0-9]{64}$','once')) && ...
        strcmp(reviewInputSHA,local_sha(reviewInputFile)), ...
        'Review input evidence changed or is unreadable.');
    % The raw source and the approved checker must belong to the same
    % isolated stage. Never accept arbitrary external input evidence.
    assert(strcmp(char(java.io.File(fileparts(reviewInputFile)).getCanonicalPath()), ...
        char(java.io.File(fileparts(proposal)).getCanonicalPath())), ...
        'Review input must be in the same staged-review directory.');
end

queueCfg=rmfield(cfg,intersect(fieldnames(cfg), ...
    {'ScanKeys','ReviewerID','ReviewNotes','ConfirmManualChanges','Action', ...
     'AcceptAutoWithoutManual','ProposedCheckerFile','ExpectedAutoSHA256', ...
     'ExpectedGroupSHA256','ExpectedLogSHA256', ...
     'ReviewInputSource','ReviewInputFile','ExpectedReviewInputSHA256', ...
     'AllowDiscretionaryReview','DiscretionaryReason', ...
     'AllowReReview','ReReviewReason','ExpectedPriorReviewStatus'}));
[R,producerFiles,groupHash]=cicada_group_review_queue(queueCfg,true,keys);
[found,qix]=ismember(keys,R.Queue.scan_key);
assert(all(found),'Scan key missing from frozen Group QC.');
Q=R.Queue(qix,:);
discretionary=~logical(Q.cicada_outlier);
discretionaryReason='';
if any(discretionary)
    % No shortcut for unflagged scans: exactly one staged proposal with
    % raw source evidence, explicit authorization and a human rationale.
    assert(numel(keys)==1 && ~isempty(proposal) && ...
        ~isempty(reviewInputSource) && ...
        isfield(cfg,'AllowDiscretionaryReview') && ...
        isequal(cfg.AllowDiscretionaryReview,true) && ...
        isfield(cfg,'DiscretionaryReason'), ...
        'Unflagged finalization requires an explicitly authorized staged review.');
    discretionaryReason=strtrim(char(string(cfg.DiscretionaryReason)));
    assert(~isempty(discretionaryReason) && numel(discretionaryReason)<=1024 && ...
        ~any(ismember(discretionaryReason,[char(9),char(10),char(13)])) && ...
        ~contains(upper(discretionaryReason),'PLACEHOLDER'), ...
        'Unflagged review rationale is missing or invalid.');
end
reReview=isfield(cfg,'AllowReReview') && isequal(cfg.AllowReReview,true);
reReviewReason='';
if reReview
    assert(numel(keys)==1 && ~isempty(proposal) && ~isempty(reviewInputSource) && ...
        isfield(cfg,'ReReviewReason') && isfield(cfg,'ExpectedPriorReviewStatus') && ...
        strcmp(string(cfg.ExpectedPriorReviewStatus),Q.review_status), ...
        'Re-review requires a source-bound staged proposal and the prior status.');
    reReviewReason=cicada_group_check_auto_rereview(Q,cfg.ReReviewReason);
else
    assert(all(~Q.review_complete),'Review already recorded; refusing silent overwrite.');
end
% The authoritative log (not a file's mere existence) is the decision record.
% For new staged edits, check every IC and all classifier evidence, so a
% spreadsheet cannot silently change the classifier's quantitative columns.
if ~isempty(proposal)
    assert(Q.manual_checker_state=="not_prepared", ...
        'A canonical Manual checker already exists; never overwrite a draft.');
    local_group_auto_selected(Q,producerFiles(qix));
    autoPath=fullfile(char(Q.task_directory), ...
        'ic_auto_selection','IC_auto_checker.csv');
    A=readtable(autoPath,'TextType','string');
    M=readtable(proposal,'TextType','string');
    [autoIds,autoLabel]=local_checker(A,autoPath);
    [proposedIds,proposedLabel]=local_checker(M,proposal);
    assert(isequal(sort(autoIds),sort(proposedIds)), ...
        'Staged IC IDs differ from Auto.');
    [tf,mi]=ismember(autoIds,proposedIds);
    assert(all(tf),'Staged IC lookup failed.');
    assert(isequal(A.Properties.VariableNames,M.Properties.VariableNames), ...
        'Staged checker cannot add/drop assessment columns.');
    % Preserve identical evidence in Auto ranking order, including missing.
    ref=A; test=M(mi,:);
    ref.SignalLabel(:)=0; test.SignalLabel(:)=0;
    assert(isequaln(ref,test), ...
        'Staged reviewer modified classifier evidence, not only SignalLabel.');
    changed=(autoLabel~=proposedLabel(mi));
    Q.changed_ic_count=nnz(changed);
    Q.changed_ic_ids=strjoin(string(autoIds(changed)),',');
    isChanged=any(changed);
    assert(isChanged || acceptWithoutManual, ...
        'A zero-change staged proposal requires AcceptAutoWithoutManual=true.');
else
    assert(all(ismember(Q.manual_checker_state, ...
        ["not_prepared","labels_unchanged","labels_changed"])), ...
        'One or more Manual checkers are invalid or Auto checkers are missing.');
    noChecker=Q.manual_checker_state=="not_prepared";
    assert(~any(noChecker) || acceptWithoutManual, ...
        'No Manual checker: explicit AcceptAutoWithoutManual=true required.');
    for j=find(noChecker(:)).'
        local_group_auto_selected(Q(j,:),producerFiles(qix(j)));
    end
    isChanged=Q.manual_checker_state=="labels_changed";
end
assert(~any(isChanged) || confirmed, ...
    'Set ConfirmManualChanges=true only after approving all changed IC labels.');
assert(~any(isChanged & Q.manual_artifacts_present), ...
    'Manual artifacts already present: verify them separately before finalization.');

logPath=char(string(cfg.ReviewLogFile));
assert(isfile(logPath),'Authoritative log is missing.');
local_expected(cfg,'ExpectedLogSHA256',logPath);
if isfield(cfg,'ExpectedGroupSHA256') && ~isempty(cfg.ExpectedGroupSHA256)
    assert(strcmp(groupHash,lower(char(string(cfg.ExpectedGroupSHA256)))), ...
        'Source file changed since staging (ExpectedGroupSHA256).');
end
if ~isempty(proposal)
    local_expected(cfg,'ExpectedAutoSHA256', ...
        fullfile(char(Q.task_directory),'ic_auto_selection','IC_auto_checker.csv'));
end
L=readtable(logPath,'FileType','text','Delimiter','\t','TextType','string');
cols={'scan_key','review_status','final_source_stage', ...
      'manual_change_reason','reviewer_id','reviewed_on','notes'};
assert(all(ismember(cols,L.Properties.VariableNames)), ...
    'Review log schema does not match the expected seven columns.');
% Empty all-text columns can otherwise be inferred as numeric on some MATLAB versions.
for ci=1:numel(cols)
    col=cols{ci};
    L.(col)=string(L.(col));
    L.(col)(ismissing(L.(col)))="";
end
logged=strip(string(L.scan_key));
assert(numel(unique(logged))==height(L),'Duplicate keys in review log.');
[found,lix]=ismember(keys,logged);
assert(all(found),'Scan absent from authoritative review log.');
priorStatuses=lower(strip(string(L.review_status(lix))));
if reReview
    assert(isscalar(priorStatuses) && strcmp(priorStatuses,Q.review_status), ...
        'Prior review status changed; start a new stage.');
else
    assert(all(ismember(priorStatuses,["pending","not_recorded","missing",""])), ...
        'Existing review log contains a nonpending decision; refusing overwrite.');
end

when=datestr(now,'yyyy-mm-dd');
newStatuses=repmat("reviewed_auto_accepted",numel(keys),1);
newStatuses(isChanged)="reviewed_manual_pending";
for k=1:numel(keys)
    ix=lix(k);
    L.review_status(ix)=newStatuses(k);
    if isChanged(k)
        L.final_source_stage(ix)=""; % not Manual until actual output verified
        L.manual_change_reason(ix)=notes(k);
    else
        L.final_source_stage(ix)="Auto";
        L.manual_change_reason(ix)="";
    end
    L.reviewer_id(ix)=reviewer;
    L.reviewed_on(ix)=string(when);
    L.notes(ix)=notes(k);
end

P=table(keys,newStatuses,Q.changed_ic_count,Q.changed_ic_ids,notes, ...
    'VariableNames',{'scan_key','review_status', ...
        'changed_ic_count','changed_ic_ids','review_notes'});
O=struct('Action',act,'Proposed',P,'Committed',false, ...
    'LogPath',logPath,'EventDirectory',"",'BackupLog',"");
if strcmp(act,'preview')
    disp(P);
    fprintf('PREVIEW only: no files were changed.\n');
    return
end

assert(~any(contains(upper(notes),'REPLACE WITH') | ...
            contains(upper(notes),'PLACEHOLDER')) && ...
       ~contains(upper(reviewer),'YOUR_REVIEWER_ID'), ...
       'Replace demonstration reviewer/notes before recording real review decisions.');

% Ensure the source hasn't changed since inspection; every decision has an
% immutable Auto+Manual checker snapshot and hash for subsequent execution.
originalLogHash=local_sha(logPath);
inputFiles=cell(numel(keys),2);
inputHashes=cell(numel(keys),2);
changeDirections=cell(numel(keys),1);
canonicalManual=cell(numel(keys),1);
for k=1:numel(keys)
    p=char(Q.task_directory(k));
    inputFiles{k,1}=fullfile(p,'ic_auto_selection','IC_auto_checker.csv');
    canonicalManual{k}=fullfile(p,'ic_auto_selection','IC_manual_checker.csv');
    inputFiles{k,2}='';
    if ~isempty(proposal)
        inputFiles{k,2}=proposal;
    elseif isfile(canonicalManual{k})
        inputFiles{k,2}=canonicalManual{k};
    end
    inputHashes{k,1}=local_sha(inputFiles{k,1});
    inputHashes{k,2}='';
    if ~isempty(inputFiles{k,2})
        inputHashes{k,2}=local_sha(inputFiles{k,2});
    end
    A=readtable(inputFiles{k,1});
    M=A;
    if ~isempty(inputFiles{k,2})
        M=readtable(inputFiles{k,2});
    end
    [seen,mi]=ismember(double(A.PotentialICs),double(M.PotentialICs));
    assert(all(seen),'Manual checker IC identity changed during sign-off.');
    changed=double(A.SignalLabel)~=double(M.SignalLabel(mi));
    entries=strings(nnz(changed),1);
    cix=find(changed);
    for j=1:numel(cix)
        n=cix(j);
        entries(j)=sprintf('IC%d:%d-to-%d',A.PotentialICs(n), ...
            A.SignalLabel(n),M.SignalLabel(mi(n)));
    end
    changeDirections{k}=cellstr(entries);
end
root=fullfile(fileparts(logPath),'review_event_snapshots');
if ~isfolder(root), mkdir(root); end
stamp=datestr(now,'yyyymmdd_HHMMSSFFF');
eventDir=fullfile(root,['review_',stamp]);
assert(~isfolder(eventDir),'Review event already exists; retry safely.');
[ok,msg]=mkdir(eventDir);
assert(ok,'Failed to create event directory: %s',msg);

for k=1:numel(keys)
    key=strrep(char(keys(k)),'/','__');
    for j=1:2
        if isempty(inputFiles{k,j}), continue; end
        suffix='auto'; if j==2, suffix='manual'; end
        dest=fullfile(eventDir,[key,'__',suffix,'.csv']);
        [ok,msg]=copyfile(inputFiles{k,j},dest);
        assert(ok,'Could not snapshot %s: %s',suffix,msg);
        assert(strcmp(local_sha(dest),inputHashes{k,j}), ...
            'IC checker changed during review snapshot.');
    end
end
% Preserve the raw staged CSV or FSLeyes export as a source-of-edit
% receipt. This is separate from the canonical full evidence checker.
reviewInputSnapshot='';
if ~isempty(reviewInputSource)
    assert(strcmp(reviewInputSHA,local_sha(reviewInputFile)), ...
        'Review input changed before source-evidence snapshot.');
    if strcmp(reviewInputSource,'FSLeyes')
        reviewInputSnapshot='approved_input_fsleyes_labels.txt';
    else
        reviewInputSnapshot='approved_input_staged_checker.csv';
    end
    dest=fullfile(eventDir,reviewInputSnapshot);
    [ok,msg]=copyfile(reviewInputFile,dest);
    assert(ok,'Could not snapshot approved input source: %s',msg);
    assert(strcmp(reviewInputSHA,local_sha(dest)), ...
        'Approved review input snapshot hash mismatch.');
end
backup=fullfile(eventDir,'review_log_BEFORE.tsv');
[ok,msg]=copyfile(logPath,backup);
assert(ok,'Could not back up original review log: %s',msg);
assert(strcmp(local_sha(backup),originalLogHash), ...
    'Review log changed during snapshot.');

event=struct();
event.Schema='cicada_group_review_event_v02';
event.GroupDir=char(string(cfg.GroupDir));
event.GroupQCSHA256=groupHash;
event.ReviewLog=logPath;
event.PreviousLogSHA256=originalLogHash;
event.TimestampLocal=datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF');
event.ReviewerID=char(reviewer);
event.Keys=cellstr(keys);
event.NewStatuses=cellstr(newStatuses);
event.ChangedICIDs=cellstr(Q.changed_ic_ids);
event.ChangeDirections=changeDirections;
event.Notes=cellstr(notes);
event.AutoSHA256=inputHashes(:,1);
event.ManualSHA256=inputHashes(:,2);
event.ManualSource=cellstr(string(inputFiles(:,2)));
event.StagedProposalUsed=~isempty(proposal);
% This is not a new exclusion or QC outlier. It is a reviewer-authorized
% inspection of a scan that the frozen automatic Group screen did not flag.
event.OutlierAtReview=cellstr(string(Q.cicada_outlier));
event.DiscretionaryReview=any(discretionary);
event.DiscretionaryReason=discretionaryReason;
event.ReReview=reReview;
event.ReReviewReason=reReviewReason;
event.PreviousStatuses=cellstr(priorStatuses);
event.ReviewInputSource=reviewInputSource;
event.ReviewInputSHA256=reviewInputSHA;
event.ReviewInputSnapshot=reviewInputSnapshot;
event.ReferenceEventStatus='prepared_before_log_commit';
local_json(fullfile(eventDir,'review_event.json'),event);

% Atomic publication of log after immutable backup and input snapshots.
assert(strcmp(local_sha(logPath),originalLogHash), ...
    'Review log was changed by another process; refusing overwrite.');
for k=1:numel(keys)
    assert(strcmp(local_sha(inputFiles{k,1}),inputHashes{k,1}), ...
        'Auto checker changed during sign-off; refusing commit.');
    if ~isempty(inputFiles{k,2})
        assert(strcmp(local_sha(inputFiles{k,2}),inputHashes{k,2}), ...
            'Manual/staged checker changed during sign-off.');
    end
end
local_expected(cfg,'ExpectedLogSHA256',logPath);
assert(strcmp(groupHash,local_sha(fullfile(char(string(cfg.GroupDir)),'group_qc.mat'))), ...
    'Group QC changed during sign-off; refusing commit.');
if ~isempty(reviewInputSource)
    assert(strcmp(reviewInputSHA,local_sha(reviewInputFile)), ...
        'Approved review input changed before log publication.');
end
% Publish a changed staged proposal to the canonical Manual checker ONLY
% after all identity/snapshot checks. No existing checker may be overwritten.
% If the later log publication fails, remove only the checker this call
% created (and only while the authoritative log is still unchanged).
% Snapshot receipts remain available to diagnose interrupted commits.
publishedChecker='';
try
    if reReview, cicada_group_check_auto_rereview(Q,reReviewReason); end
    if ~isempty(proposal) && any(isChanged)
        dest=canonicalManual{1};
        assert(~isfile(dest), 'A Manual checker appeared concurrently; abort.');
        tmpChecker=[tempname(fileparts(dest)),'.csv'];
        % Remove the temporary copy on any interrupted publication path.
        tmpCheckerCleanup=onCleanup(@()local_remove(tmpChecker)); %#ok<NASGU>
        [ok,msg]=copyfile(proposal,tmpChecker);
        assert(ok && strcmp(local_sha(tmpChecker),inputHashes{1,2}), ...
            'Cannot stage verified Manual checker: %s',msg);
        assert(~isfile(dest), 'Manual checker appeared concurrently; abort.');
        [ok,msg]=movefile(tmpChecker,dest);
        assert(ok,'Cannot publish approved Manual checker: %s',msg);
        publishedChecker=dest;
        assert(strcmp(local_sha(dest),inputHashes{1,2}), ...
            'Published Manual checker hash mismatch.');
    end
    tmp=[tempname(fileparts(logPath)),'.tsv'];
    cleanup=onCleanup(@()local_remove(tmp)); %#ok<NASGU>
    writetable(L,tmp,'FileType','text','Delimiter',char(9));
    assert(isfile(tmp),'Failed to stage review log.');
    % Recheck the authoritative source immediately before replacing it.
    assert(strcmp(local_sha(logPath),originalLogHash), ...
        'Review log changed during preparation; refusing overwrite.');
    [ok,msg]=movefile(tmp,logPath,'f');
    assert(ok,'Failed to publish updated review log: %s',msg);
catch ME
    % A checker is not approved merely because it exists on disk. Do not
    % leave a new checker behind when its matching review log was not
    % published. Never delete a pre-existing checker or one whose content
    % has changed since this call created it.
    if ~isempty(publishedChecker) && isfile(publishedChecker)
        if isfile(logPath) && ...
                strcmp(local_sha(logPath),originalLogHash) && ...
                strcmp(local_sha(publishedChecker),inputHashes{1,2})
            try
                delete(publishedChecker);
            catch cleanupErr
                warning('CICADA:ReviewCheckerRollbackFailed', ...
                    'Could not remove unapproved checker %s: %s', ...
                    publishedChecker,cleanupErr.message);
            end
        else
            warning('CICADA:ReviewCommitNeedsReconciliation', ...
                ['Review commit interrupted after checker publication; ', ...
                 'inspect the authoritative log and checker: %s'], ...
                publishedChecker);
        end
    end
    rethrow(ME);
end
O.Committed=true;
O.EventDirectory=string(eventDir);
O.BackupLog=string(backup);
O.NewLogSHA256=string(local_sha(logPath));
fprintf('Recorded %d human review decisions. Prior TSV backed up in:\n%s\n', ...
    numel(keys),eventDir);
end

function local_group_auto_selected(Q,producerFile)
% Use the scan-order-validated provenance from this call's queue load.
% All existing source-hash and final publication guards remain active.
assert(isscalar(producerFile) && ~ismissing(producerFile) && ...
    strlength(producerFile)>0, ...
    'Cannot prove that Group selected Auto classifications.');
path=char(producerFile);
[~,name,ext]=fileparts(path);
assert(strcmp([name ext],'auto_noise_dist_ICs.csv') && isfile(path), ...
    'No verified Group Auto-selected producer noise list.');
autoPath=fullfile(char(Q.task_directory), ...
    'ic_auto_selection','IC_auto_checker.csv');
A=readtable(autoPath,'TextType','string');
[ids,labels]=local_checker(A,autoPath);
raw=strtrim(fileread(path));
actual=sort(ids(labels==0));
if isempty(raw)
    declared=zeros(0,1);
else
    declared=str2double(string(regexp(raw,'[,\s]+','split')));
    assert(all(isfinite(declared) & declared==fix(declared) & ...
        declared>=1 & declared<=numel(ids)) && ...
        numel(unique(declared))==numel(declared), ...
        'Producer Auto noise IC identifiers are invalid.');
end
assert(isequal(actual(:),sort(declared(:))), ...
    'Group producer-selected noise list disagrees with Auto checker.');
end

function [ids,labels]=local_checker(T,path)
assert(all(ismember({'PotentialICs','SignalLabel'},T.Properties.VariableNames)), ...
    'Missing staged IC columns: %s',path);
ids=str2double(string(T.PotentialICs(:)));
labels=str2double(string(T.SignalLabel(:)));
assert(all(isfinite(ids) & ids==fix(ids) & ids>=1) && ...
    numel(unique(ids))==numel(ids) && ...
    isequal(sort(ids),(1:numel(ids))') && ...
    all(ismember(labels,[0,1])), ...
    'Invalid component IDs or non-binary classification: %s',path);
end

function local_expected(cfg,field,path)
if isfield(cfg,field) && ~isempty(cfg.(field))
    expected=lower(char(string(cfg.(field))));
    assert(strcmp(expected,local_sha(path)), ...
        'Source file changed since staging (%s): %s',field,path);
end
end

function local_json(path,record)
fid=fopen(path,'w');
assert(fid>=0,'Could not create review event JSON: %s',path);
fwrite(fid,jsonencode(record),'char');
fclose(fid);
end

function h=local_sha(file)
assert(isfile(file),'Cannot hash absent file: %s',file);
fid=fopen(file,'rb');
assert(fid>=0,'Cannot read file for hash: %s',file);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1048576,'*uint8');
    if isempty(bytes), break; end
    d.update(bytes);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function local_remove(path)
if isfile(path), delete(path); end
end
