function O = cicada_group_review_stage(cfg)
% CICADA_GROUP_REVIEW_STAGE  Staged Group IC review; no silent decisions.
%
% START (creates a VISIBLE staging folder outside CICADA derivatives):
%   cfg = struct('Action','start','GroupDir',savedGroup, ...
%       'CicadaRoot',cicadaSubjectRoot,'ReviewLogFile',authoritativeTSV, ...
%       'ScanKey','sub-123/ses-01/rest', ...
%       'ReviewWorkspaceRoot',fullfile(getenv('HOME'),'Downloads','CICADA_review_staging'));
%   S = cicada_group_review_stage(cfg);
%
% Edit S.StagedCSV in your spreadsheet OR save FSLeyes labels to an export
% file in S.StageDirectory. Never save FSLeyes output over a source CSV.
% PREVIEW (no changes anywhere):
%   cfg.Action='preview'; cfg.StageDirectory=S.StageDirectory;
%   P = cicada_group_review_stage(cfg);
%   % Optional: cfg.FSLeyesExport='/path/to/exported_labels.txt';
% COMMIT (requires an explicit human decision and confirmation):
%   cfg.Action='commit'; cfg.ReviewerID='researcher';
%   cfg.ConfirmCommit=true; cfg.ConfirmManualChanges=true; % if changed
%   A = cicada_group_review_stage(cfg);
%
% Review decisions are subject to the EXISTING Group QC flag and log guards.
% Stage folders contain no BOLD images. Preview/commit rehashes original
% group, Auto checker, and review log against the START manifest. The
% canonical Manual checker is created only by the guarded finalizer on an
% explicitly confirmed changed-label commit, never at START.
%
% Default: flagged, pending, Auto-selected scans only. A researcher may
% explicitly authorize an unflagged scan at START with a review rationale.
% That decision is frozen in the stage manifest and the final review event.
% Existing canonical Manual drafts are never overwritten.
% Optional OpenInspectionReport=false (default) avoids extra HTML windows.

assert(nargin==1 && isstruct(cfg) && isscalar(cfg), ...
    'Pass a scalar configuration struct.');
needed={'GroupDir','CicadaRoot','ReviewLogFile','ScanKey'};
assert(all(isfield(cfg,needed)),'Missing GroupDir/CicadaRoot/ReviewLogFile/ScanKey.');
act='start';
if isfield(cfg,'Action') && ~isempty(cfg.Action)
    act=lower(char(string(cfg.Action)));
end
assert(ismember(act,{'start','preview','commit'}), ...
    'Action must be start, preview, or commit.');
key=string(cfg.ScanKey);
assert(isscalar(key) && ~ismissing(key) && ...
    ~isempty(regexp(char(key),'^sub-[A-Za-z0-9]+/ses-[A-Za-z0-9]+/[A-Za-z0-9_-]+$','once')), ...
    'Invalid scan key for staged reviewer.');
root=char(string(cfg.CicadaRoot));
G=char(string(cfg.GroupDir));
log=char(string(cfg.ReviewLogFile));
assert(isfile(log),'Existing authoritative review log is required.');
R=cicada_group_review_queue(struct('GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',log));
hit=find(R.Queue.scan_key==key);
assert(numel(hit)==1,'Scan key missing/ambiguous in frozen Group QC.');
Q=R.Queue(hit,:);
assert(~Q.review_complete && ~Q.review_unresolved, ...
    ['Scan already has a recorded/deferred decision: refusing duplicate ', ...
     'or unresolvable staging. Reconcile the recorded decision first.']);
discretionary=~logical(Q.cicada_outlier);
discretionaryReason='';
if discretionary && strcmp(act,'start')
    assert(isfield(cfg,'AllowDiscretionaryReview') && ...
        isequal(cfg.AllowDiscretionaryReview,true), ...
        'Unflagged review requires explicit AllowDiscretionaryReview=true.');
    assert(isfield(cfg,'DiscretionaryReason'), ...
        'Unflagged review requires a documented rationale.');
    discretionaryReason=strtrim(char(string(cfg.DiscretionaryReason)));
    local_validate_discretionary_reason(discretionaryReason);
end
assert(ismember(Q.manual_checker_state,["not_prepared","labels_unchanged"]), ...
    'Existing changed/invalid Manual draft: resolve separately; no overwrites.');
assert(Q.manual_checker_state=="not_prepared", ...
    'An existing canonical Manual checker must be resolved before staging.');
taskDir=char(Q.task_directory);
auto=fullfile(taskDir,'ic_auto_selection','IC_auto_checker.csv');
manual=fullfile(taskDir,'ic_auto_selection','IC_manual_checker.csv');
assert(isfile(auto) && ~isfile(manual),'Auto checker missing or Manual draft exists.');
assert(isfile(fullfile(G,'group_qc.mat')),'Group QC file missing.');
S=load(fullfile(G,'group_qc.mat'),'Group_QC');
assert(isfield(S.Group_QC,'Provenance') && ...
    isfield(S.Group_QC.Provenance,'Runs') && ...
    numel(S.Group_QC.Provenance.Runs)==height(R.Queue), ...
    'No scan-matched Group selection provenance.');
prov=S.Group_QC.Provenance.Runs(hit);
assert(isfield(prov,'ICSelectionFile') && ...
    strlength(string(prov.ICSelectionFile))>0, ...
    'Missing producer IC-selection provenance.');
noiseFile=char(string(prov.ICSelectionFile));
[~,name,ext]=fileparts(noiseFile);
assert(strcmp([name ext],'auto_noise_dist_ICs.csv') && isfile(noiseFile), ...
    'Staged reviewer currently requires a verified Group-selected Auto source.');
A=readtable(auto,'TextType','string');
[ids,labels]=local_checker(A,auto);
noise=local_noise_ids(noiseFile,numel(ids));
assert(isequal(sort(ids(labels==0)),noise(:)), ...
    'Group-selected noise IC list disagrees with original Auto checker.');

O=struct('Action',string(act),'ScanKey',key,'StageDirectory',"", ...
    'StagedCSV',"",'Proposed',table(),'Committed',false, ...
    'DiscretionaryReview',discretionary, ...
    'DiscretionaryReason',string(discretionaryReason));
if strcmp(act,'start')
    assert(isfield(cfg,'ReviewWorkspaceRoot') && ...
        ~isempty(cfg.ReviewWorkspaceRoot), ...
        'Specify a separate ReviewWorkspaceRoot (e.g. Downloads/CICADA_review_staging).');
    workspace=char(string(cfg.ReviewWorkspaceRoot));
    % Avoid any accidental subject/Group/log write through the workspace.
    assert(~local_within(workspace,root) && ~local_within(workspace,G), ...
        'ReviewWorkspaceRoot must be outside CICADA and Group outputs.');
    if ~isfolder(workspace), mkdir(workspace); end
    assert(isfolder(workspace),'Cannot create reviewer workspace.');
    session=char(regexprep(key,'[^A-Za-z0-9_-]','_'));
    session=[session,'_',datestr(now,'yyyymmdd_HHMMSSFFF')];
    folder=fullfile(workspace,['CICADA_STAGE_',session]);
    assert(~isfolder(folder),'Staged-review folder collision.');
    [ok,msg]=mkdir(folder);
    assert(ok,'Cannot create stage directory: %s',msg);
    staged=fullfile(folder,'CICADA_STAGED_IC_checker.csv');
    baseline=fullfile(folder,'CICADA_AUTO_REFERENCE.csv');
    [ok,msg]=copyfile(auto,staged);
    assert(ok,'Cannot create staged checker: %s',msg);
    [ok,msg]=copyfile(auto,baseline);
    assert(ok,'Cannot snapshot Auto reference: %s',msg);
    manifest=struct('Schema','CICADA_Group_Review_Stage_v01', ...
        'ScanKey',char(key), 'GroupDir',G, 'CicadaRoot',root, ...
        'StageDirectory',folder, ...
        'ReviewLogFile',log,'AutoFile',auto, ...
        'AutoSHA256',local_sha(auto), ...
        'GroupSHA256',local_sha(fullfile(G,'group_qc.mat')), ...
        'LogSHA256',local_sha(log), ...
        'ProducerNoiseSHA256',local_sha(noiseFile), ...
        'ProducerNoiseFile',noiseFile, ...
        'OriginalStageSHA256',local_sha(staged), ...
        'DiscretionaryReview',discretionary, ...
        'DiscretionaryReason',discretionaryReason, ...
        'CreatedLocal',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'));
    local_json(fullfile(folder,'stage_manifest.json'),manifest);
    local_instructions(fullfile(folder,'README_review_instructions.txt'));
    O.StageDirectory=string(folder);
    O.StagedCSV=string(staged);
    O.FSLeyesExportSuggestion=string(fullfile(folder, ...
        'CICADA_FSLeyes_export.txt'));
    launch=true;
    if isfield(cfg,'LaunchViewer'), launch=isequal(cfg.LaunchViewer,true); end
    if launch
        % HTML is optional, including in an editable staged session.
        openInspectionReport=false;
        if isfield(cfg,'OpenInspectionReport') && ...
                ~isempty(cfg.OpenInspectionReport)
            assert(islogical(cfg.OpenInspectionReport) && ...
                isscalar(cfg.OpenInspectionReport), ...
                'OpenInspectionReport must be scalar logical.');
            openInspectionReport=cfg.OpenInspectionReport;
        end
        assert(exist('cicada_review_ics','file')==2, ...
            'cicada_review_ics must be on the MATLAB path.');
        O.Viewer=cicada_review_ics(taskDir,'InspectionOnly',true, ...
            'SelectedSource','Auto','GroupSelectionFile',noiseFile, ...
            'OpenCSV',false,'OpenReferenceCSV',false, ...
            'StagingSession',true, ...
            'OpenReport',openInspectionReport,'Layout','auto');
        % Separate editable stage, not the source Manual checker.
        local_open(staged);
    end
    fprintf('STAGED reviewer: %s\n',folder);
    fprintf('Edit temporary CSV: %s\n',staged);
    fprintf('Or save FSLeyes labels to: %s\n',char(O.FSLeyesExportSuggestion));
    fprintf('No subject Manual checker or review decision has been written.\n');
    return
end

assert(isfield(cfg,'StageDirectory') && ~isempty(cfg.StageDirectory), ...
    'Preview/commit requires StageDirectory from the start action.');
folder=char(string(cfg.StageDirectory));
assert(isfolder(folder),'StageDirectory does not exist.');
manifestPath=fullfile(folder,'stage_manifest.json');
assert(isfile(manifestPath),'Missing original stage_manifest.json.');
m=jsondecode(fileread(manifestPath));
assert(strcmp(string(m.Schema),'CICADA_Group_Review_Stage_v01') && ...
    strcmp(string(m.ScanKey),key) && ...
    strcmp(string(m.GroupDir),string(G)) && ...
    strcmp(string(m.CicadaRoot),string(root)) && ...
    strcmp(string(m.ReviewLogFile),string(log)) && ...
    strcmp(string(m.StageDirectory),string(folder)), ...
    'Stage metadata does not match requested scan/source.');
assert(~local_within(folder,root) && ~local_within(folder,G), ...
    'Stage location must remain outside CICADA/Group outputs.');
% An unflagged review can only finish from an explicitly authorized START.
if discretionary
    assert(isfield(m,'DiscretionaryReview') && ...
        isequal(m.DiscretionaryReview,true) && ...
        isfield(m,'DiscretionaryReason'), ...
        'Unflagged review lacks explicit staged authorization.');
    discretionaryReason=strtrim(char(string(m.DiscretionaryReason)));
    local_validate_discretionary_reason(discretionaryReason);
else
    assert(~isfield(m,'DiscretionaryReview') || ...
        isequal(m.DiscretionaryReview,false), ...
        'Staged flag status disagrees with frozen Group QC.');
end
O.DiscretionaryReason=string(discretionaryReason);
assert(strcmp(local_sha(auto),char(m.AutoSHA256)) && ...
    strcmp(local_sha(fullfile(G,'group_qc.mat')),char(m.GroupSHA256)) && ...
    strcmp(local_sha(log),char(m.LogSHA256)) && ...
    strcmp(local_sha(noiseFile),char(m.ProducerNoiseSHA256)) && ...
    strcmp(string(m.ProducerNoiseFile),string(noiseFile)), ...
    'A source file changed since staging; start a new review session.');
assert(strcmp(local_sha(fullfile(folder,'CICADA_AUTO_REFERENCE.csv')), ...
    char(m.AutoSHA256)),'Staged Auto reference has changed.');

staged=fullfile(folder,'CICADA_STAGED_IC_checker.csv');
assert(isfile(staged),'Staged CSV missing.');
E=readtable(staged,'TextType','string');
[eids,elabels]=local_checker(E,staged);
assert(isequal(A.Properties.VariableNames,E.Properties.VariableNames), ...
    'Staged CSV column schema was altered.');
[match,ix]=ismember(ids,eids);
assert(all(match),'Staged checker missing IC IDs.');
cleanA=A; cleanE=E(ix,:);
cleanA.SignalLabel(:)=0; cleanE.SignalLabel(:)=0;
assert(isequaln(cleanA,cleanE), ...
    'Staged checker altered evidence columns; only SignalLabel may change.');
csvLabels=elabels(ix);
useLabels=csvLabels;
choice='CSV';
if isfield(cfg,'FSLeyesExport') && ~isempty(cfg.FSLeyesExport)
    path=char(string(cfg.FSLeyesExport));
    assert(isfile(path),'FSLeyes export not found.');
    fsLabels=local_read_export(path,numel(ids));
    fsRank=fsLabels(ids);
    csvChanged=any(csvLabels~=labels);
    fsChanged=any(fsRank~=labels);
    assert(~(csvChanged && fsChanged && any(csvLabels~=fsRank)), ...
        'CSV and FSLeyes contain conflicting changes. Resolve explicitly.');
    if fsChanged
        useLabels=fsRank;
        choice='FSLeyes';
    end
end
proposed=A;
proposed.SignalLabel=useLabels;
changed=(labels~=useLabels);
C=table(ids(changed),labels(changed),useLabels(changed), ...
    'VariableNames',{'IC','AutoSignalLabel','ProposedSignalLabel'});
O.StageDirectory=string(folder);
O.StagedCSV=string(staged);
O.Proposed=C;
O.ChangedCount=height(C);
O.ProposedSource=string(choice);
O.ProposalFingerprint=local_proposal_fingerprint(ids,useLabels,choice);
if strcmp(act,'preview')
    fprintf('PREVIEW: %s; %d proposed changes from %s. Nothing committed.\n', ...
        char(key),height(C),choice);
    disp(C);
    return
end
if isfield(cfg,'ExpectedProposalFingerprint') && ~isempty(cfg.ExpectedProposalFingerprint)
    assert(strcmp(char(string(cfg.ExpectedProposalFingerprint)), ...
        char(O.ProposalFingerprint)), ...
        'Staged labels/source changed after preview; preview again before approval.');
end
assert(isfield(cfg,'ConfirmCommit') && isequal(cfg.ConfirmCommit,true), ...
    'ConfirmCommit=true is required for a recorded review.');
assert(isfield(cfg,'ReviewerID') && ~isempty(cfg.ReviewerID), ...
    'ReviewerID is required for a completed human review.');
assert(height(C)==0 || (isfield(cfg,'ConfirmManualChanges') && ...
    isequal(cfg.ConfirmManualChanges,true)), ...
    'Changing labels requires ConfirmManualChanges=true.');

% Only stage support products are written before finalizer commit.
proposalPath=fullfile(folder,'CICADA_APPROVAL_PROPOSAL.csv');
assert(~isfile(proposalPath), ...
    'An approval proposal already exists in this session; use a new stage.');
writetable(proposed,proposalPath);
assert(isfile(proposalPath),'Cannot write proposed checker.');
final=struct('GroupDir',G,'CicadaRoot',root,'ReviewLogFile',log, ...
    'ScanKeys',key,'ReviewerID',cfg.ReviewerID, ...
    'ProposedCheckerFile',proposalPath, ...
    'ExpectedAutoSHA256',char(m.AutoSHA256), ...
    'ExpectedGroupSHA256',char(m.GroupSHA256), ...
    'ExpectedLogSHA256',char(m.LogSHA256), ...
    'AcceptAutoWithoutManual',true, ...
    'AllowDiscretionaryReview',discretionary, ...
    'DiscretionaryReason',discretionaryReason, ...
    'ConfirmManualChanges',height(C)>0, ...
    'Action','commit');
% Preserve the EXACT input used to choose the approved labels. The
% proposed checker alone cannot tell whether edits originated in FSLeyes
% or the staged CSV. The finalizer snapshots this source in the audit event.
if strcmp(choice,'FSLeyes')
    inputPath=char(string(cfg.FSLeyesExport));
else
    inputPath=staged;
end
final.ReviewInputSource=choice;
final.ReviewInputFile=inputPath;
final.ExpectedReviewInputSHA256=local_sha(inputPath);
if isfield(cfg,'ReviewNotes'), final.ReviewNotes=cfg.ReviewNotes; end
O.Finalization=cicada_group_review_finalize(final);
O.Committed=O.Finalization.Committed;
fprintf('Staged review committed: %s; %d IC label changes.\n',char(key),height(C));
end

function local_validate_discretionary_reason(reason)
assert(ischar(reason) && ~isempty(strtrim(reason)) && ...
    numel(reason)<=1024 && ...
    ~any(ismember(reason,[char(9),char(10),char(13)])) && ...
    ~contains(upper(reason),'PLACEHOLDER'), ...
    'Unflagged discretionary review requires a concise, single-line rationale.');
end

function h=local_proposal_fingerprint(ids,labels,source)
% Stable across display order; binds both approved IC labels AND source.
rows=sortrows([double(ids(:)),double(labels(:))],1);
payload=[char(string(source)),'|',sprintf('%d:%d;',rows.')];
d=java.security.MessageDigest.getInstance('SHA-256');
d.update(uint8(payload));
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function [ids,labels]=local_checker(T,path)
assert(all(ismember({'PotentialICs','SignalLabel'}, ...
    T.Properties.VariableNames)),'Missing checker columns: %s',path);
ids=str2double(string(T.PotentialICs(:)));
labels=str2double(string(T.SignalLabel(:)));
assert(all(isfinite(ids) & ids==fix(ids)) && ...
    isequal(sort(ids),(1:numel(ids))') && all(ismember(labels,[0,1])), ...
    'IC IDs or SignalLabel values are invalid: %s',path);
end

function noise=local_noise_ids(path,n)
raw=strtrim(fileread(path));
if isempty(raw), noise=zeros(0,1); return; end
x=str2double(string(regexp(raw,'[,\s]+','split')));
assert(all(isfinite(x) & x==fix(x) & x>=1 & x<=n) && ...
    numel(unique(x))==numel(x),'Invalid producer noise IDs.');
noise=sort(x(:));
end

function labels=local_read_export(path,n)
% FIX/FSLeyes export. Accept only a single unambiguous Signal or
% Unclassified noise label for EVERY IC, and verify the optional bad list.
contents=fileread(path);
rows=regexp(contents,'\r\n|\n|\r','split');
labels=nan(n,1); seen=false(n,1); bad=[];
for k=1:numel(rows)
    line=strtrim(rows{k});
    if isempty(line), continue; end
    if startsWith(line,'[') && endsWith(line,']')
        payload=strtrim(line(2:end-1));
        if ~isempty(payload)
            bad=str2double(string(strtrim(strsplit(payload,','))));
            assert(all(isfinite(bad)),'Invalid FSLeyes noise list.');
        end
        continue
    end
    t=regexp(line,'^(\d+)\s*,\s*(.+)$','tokens','once');
    if isempty(t),continue;end
    id=str2double(t{1});
    assert(isfinite(id) && id==fix(id) && id>=1 && id<=n && ...
        ~seen(id),'Invalid/duplicate IC identifier in FSLeyes export.');
    parts=strtrim(string(strsplit(t{2},',')));
    while ~isempty(parts)
        last=parts(end);
        if any(strcmpi(last,["true","false"])) || ...
                ~isnan(str2double(last))
            parts(end)=[];
        else
            break
        end
    end
    assert(numel(parts)==1 && ...
        any(strcmpi(parts,["Signal","Unclassified noise"])), ...
        'IC %d must have exactly one binary Signal/Noise label.',id);
    labels(id)=double(strcmpi(parts(1),'Signal'));
    seen(id)=true;
end
assert(all(seen),'FSLeyes export must explicitly classify every IC.');
if ~isempty(bad)
    assert(all(bad>=1 & bad<=n & bad==fix(bad)) && ...
        numel(unique(bad))==numel(bad) && ...
        isequal(sort(bad(:)),find(labels==0)), ...
        'FSLeyes rejected-component list contradicts IC labels.');
end
end

function inside=local_within(path,root)
% Check canonical paths (including symlinks), with a path separator boundary.
p=char(java.io.File(path).getCanonicalPath());
r=char(java.io.File(root).getCanonicalPath());
inside=strcmp(p,r) || startsWith(p,[r,filesep]);
end

function h=local_sha(path)
assert(isfile(path),'Missing source file: %s',path);
fid=fopen(path,'rb');
assert(fid>=0,'Cannot read file for hash: %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1048576,'*uint8');
    if isempty(bytes),break;end
    d.update(bytes);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function local_json(path,data)
fid=fopen(path,'w');
assert(fid>=0,'Could not create stage manifest: %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
fwrite(fid,jsonencode(data),'char');
end

function local_instructions(path)
fid=fopen(path,'w');
assert(fid>=0,'Cannot write staged reviewer instructions.');
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,['CICADA STAGED IC REVIEW - NOT AN APPROVED REVIEW\n', ...
    'Use the custom FSLeyes orthographic classification panel for quick labels.\n', ...
    'FSLeyes Save labels: export to this folder, under a new .txt filename.\n', ...
    'OR edit CICADA_STAGED_IC_checker.csv using the original SignalLabel (1/0).\n', ...
    'Do not change component IDs or quantitative assessment columns.\n', ...
    'If both CSV and FSLeyes have conflicting edits, preview fails closed.\n', ...
    'Closing FSLeyes commits NOTHING.\n', ...
    'Call cicada_group_review_stage with Action=preview, then explicit commit.\n', ...
    'If accepted unchanged, no Manual checker or image processing is needed.\n', ...
    'If approved changed, Manual CICADA is required before Group can use it.\n']);
end

function local_open(path)
if ismac
    cmd=['open ',local_quote(path),' >/dev/null 2>&1 &'];
elseif isunix
    cmd=['xdg-open ',local_quote(path),' >/dev/null 2>&1 &'];
else
    winopen(path);return
end
if system(cmd)~=0
    warning('CICADA:ReviewStage:Open', ...
        'Could not open staged CSV automatically: %s',path);
end
end

function q=local_quote(s)
ap=char(39);q=[ap,strrep(s,ap,[ap,char(34),ap,char(34),ap]),ap];
end
