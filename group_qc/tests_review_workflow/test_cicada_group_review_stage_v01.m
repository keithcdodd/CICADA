function test_cicada_group_review_stage_v01()
% Fully synthetic review stage/commit test. NO FSL, no live/group source edits.
base=tempname;
mkdir(base);
c=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group');mkdir(G);
root=fullfile(base,'cicada');mkdir(root);
Ldir=fullfile(base,'review_log');mkdir(Ldir);
W=fullfile(base,'staging');
keys=["sub-101/ses-01/rest";"sub-102/ses-01/rest"; ...
    "sub-103/ses-01/rest";"sub-104/ses-01/rest";"sub-105/ses-01/rest"];
flags=logical([1;1;1;0;1]);
T=table(["101";"102";"103";"104";"105"],repmat("01",5,1), ...
    repmat("rest",5,1),flags,~flags, ...
    'VariableNames',{'subject','session','task', ...
    'cicada_outliers','image_keep'});
Group_QC=struct('final_qc_table',T);
for k=1:5
    p=fullfile(root,char("sub-"+T.subject(k)),'ses-01','rest');
    mkdir(p);mkdir(fullfile(p,'ic_auto_selection'));
    a=table((1:3)',[1;0;1],(11:13)', ...
        'VariableNames',{'PotentialICs','SignalLabel','AssessmentMetric'});
    writetable(a,fullfile(p,'ic_auto_selection','IC_auto_checker.csv'));
    noise=fullfile(p,'ic_auto_selection','auto_noise_dist_ICs.csv');
    fid=fopen(noise,'w');fprintf(fid,'2\n');fclose(fid);
    Group_QC.Provenance.Runs(k)=struct( ...
        'Subject',char(T.subject(k)),'Session','01','Task','rest', ...
        'ICSelectionFile',noise); %#ok<AGROW>
end
save(fullfile(G,'group_qc.mat'),'Group_QC');
L=table(keys,repmat("pending",5,1),repmat("",5,1), ...
    repmat("",5,1),repmat("",5,1),repmat("",5,1), ...
    repmat("",5,1), ...
    'VariableNames',{'scan_key','review_status','final_source_stage', ...
    'manual_change_reason','reviewer_id','reviewed_on','notes'});
log=fullfile(Ldir,'review_log.tsv');
writetable(L,log,'FileType','text','Delimiter','\t');

% No Manual checker created merely by START, PREVIEW, or opening viewer.
cfg=struct('Action','start','GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',log,'ScanKey',keys(1), ...
    'ReviewWorkspaceRoot',W,'LaunchViewer',false);
logBefore=local_sha(log);
auto1=fullfile(root,'sub-101','ses-01','rest', ...
    'ic_auto_selection','IC_auto_checker.csv');
manual1=fullfile(root,'sub-101','ses-01','rest', ...
    'ic_auto_selection','IC_manual_checker.csv');
autoHash=local_sha(auto1);
% A stale dashboard must not stage a review against a replacement result.
stale=cfg; stale.ExpectedGroupSHA256=repmat('0',1,64);
failed=false;
try, cicada_group_review_stage(stale); catch ME
    failed=contains(ME.message,'Group QC changed since dashboard opened');
end
assert(failed && ~isfolder(W) && ~isfile(manual1) && ...
    strcmp(local_sha(log),logBefore),'Stale dashboard was not rejected.');
bad=cfg; bad.OpenStagedCSV='yes';
failed=false;
try, cicada_group_review_stage(bad); catch ME
    failed=contains(ME.message,'OpenStagedCSV must be a scalar logical');
end
assert(failed && ~isfolder(W) && strcmp(local_sha(log),logBefore), ...
    'Invalid spreadsheet option must fail before staging.');
valid=cfg; valid.ExpectedGroupSHA256=local_sha(fullfile(G,'group_qc.mat'));
S=cicada_group_review_stage(valid);
assert(isfolder(S.StageDirectory) && isfile(S.StagedCSV) && ...
    ~isfile(manual1),'Starting staged review unexpectedly wrote Manual checker.');
assert(strcmp(local_sha(log),logBefore) && ...
    strcmp(local_sha(auto1),autoHash));
cfg.Action='preview';cfg.StageDirectory=S.StageDirectory;
P=cicada_group_review_stage(cfg);
assert(P.ChangedCount==0 && ~P.Committed && ...
    ~isfile(manual1) && strcmp(local_sha(log),logBefore), ...
    'Preview must remain read-only.');

% No-change acceptance requires explicit commit+reviewer; NO Manual checker.
cfg.Action='commit';cfg.ReviewerID='synthetic_tester';
failed=false;
try, cicada_group_review_stage(cfg); catch, failed=true; end
assert(failed && strcmp(local_sha(log),logBefore), ...
    'Missing ConfirmCommit did not fail closed.');
cfg.ConfirmCommit=true;
C=cicada_group_review_stage(cfg);
assert(C.Committed && ~isfile(manual1), ...
    'Accepting Auto unchanged must not create a Manual checker.');
L2=readtable(log,'FileType','text','Delimiter','\t','TextType','string');
assert(L2.review_status(1)=="reviewed_auto_accepted" && ...
    L2.final_source_stage(1)=="Auto" && ...
    L2.review_status(2)=="pending", ...
    'Review log no-change disposition incorrect.');

% Changed-label CSV: complete approval, exact checker, pending Manual.
cfg.ScanKey=keys(2);cfg.Action='start';
cfg=rmfield(cfg,intersect(fieldnames(cfg), ...
    {'StageDirectory','ConfirmCommit','ReviewerID'}));
S2=cicada_group_review_stage(cfg);
m=readtable(S2.StagedCSV,'TextType','string');
m.SignalLabel(2)=1; % IC2 Noise->Signal
writetable(m,S2.StagedCSV);
cfg.Action='preview';cfg.StageDirectory=S2.StageDirectory;
P2=cicada_group_review_stage(cfg);
assert(P2.ChangedCount==1 && P2.Proposed.IC==2 && ...
    P2.Proposed.ProposedSignalLabel==1, ...
    'Changed-label preview is incorrect.');
auto2=fullfile(root,'sub-102','ses-01','rest', ...
    'ic_auto_selection','IC_auto_checker.csv');
manual2=fullfile(root,'sub-102','ses-01','rest', ...
    'ic_auto_selection','IC_manual_checker.csv');
assert(~isfile(manual2),'A preview must not publish an IC checker.');
cfg.Action='commit';cfg.ReviewerID='synthetic_tester';
cfg.ConfirmCommit=true;
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed && ~isfile(manual2), ...
    'Changed ICs without ConfirmManualChanges must fail.');
cfg.ConfirmManualChanges=true;
C2=cicada_group_review_stage(cfg);
assert(C2.Committed && isfile(manual2));
manualCheck=readtable(manual2);
assert(manualCheck.SignalLabel(2)==1);
assert(isequal(local_sha(auto2),local_sha(fullfile( ...
    S2.StageDirectory,'CICADA_AUTO_REFERENCE.csv'))));
L3=readtable(log,'FileType','text','Delimiter','\t','TextType','string');
st=string(L3.final_source_stage(2));
assert(L3.review_status(2)=="reviewed_manual_pending" && ...
    (ismissing(st) || strlength(st)==0), ...
    'Changed review was incorrectly marked applied.');

% Recommitting or changing an authoritative log refuses to publish again.
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Duplicate commit was not rejected.');

% FSLeyes labels can be used instead of editing the numeric CSV.
cfg.Action='start';cfg.ScanKey=keys(3);
cfg=rmfield(cfg,intersect(fieldnames(cfg), ...
    {'StageDirectory','ConfirmCommit','ConfirmManualChanges','ReviewerID'}));
S3=cicada_group_review_stage(cfg);
export=fullfile(S3.StageDirectory,'Untitled');
fid=fopen(export,'w');
fprintf(fid,'%s\n','/example/melodic');
fprintf(fid,'1, Signal, False\n');
fprintf(fid,'2, Signal, False\n');
fprintf(fid,'3, Signal, False\n');
fprintf(fid,'[]\n');
fclose(fid);
cfg.Action='preview'; cfg.StageDirectory=S3.StageDirectory;
P3=cicada_group_review_stage(cfg); % automatic discovery, no filename hint
assert(P3.ChangedCount==1 && P3.ProposedSource=="FSLeyes" && ...
    P3.Proposed.IC==2, 'Valid FSLeyes export was not recognized.');
assert(P3.ReviewInputFile==string(export));
% Multiple candidates never silently choose the most recent or named file.
other=fullfile(S3.StageDirectory,'other.labels');
copyfile(export,other);
failed=false;
try, cicada_group_review_stage(cfg); catch ME
    failed=strcmp(ME.identifier,'CICADA:Review:MultipleExports');
end
assert(failed,'Ambiguous exports did not fail closed.');
cfg.FSLeyesExport=export;
Psel=cicada_group_review_stage(cfg);
assert(strcmp(Psel.ProposalFingerprint,P3.ProposalFingerprint));
% Explicit source path outside this fresh stage is never accepted.
wrong=cfg;wrong.FSLeyesExport=fullfile(W,'old_labels.txt');
copyfile(export,wrong.FSLeyesExport);
failed=false;
try, cicada_group_review_stage(wrong); catch,failed=true;end
assert(failed,'Export from outside the current stage was accepted.');
delete(other);


% Two disagreement sources must not silently overwrite each other.
m=readtable(S3.StagedCSV);
m.SignalLabel(1)=0;
writetable(m,S3.StagedCSV);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Conflicting FSLeyes vs CSV labels were not rejected.');

% An incomplete/unknown FSLeyes export is never interpreted as Noise.
fid=fopen(export,'w');
fprintf(fid,'/example/melodic\n1, Signal, False\n2, Unknown, True\n');
fclose(fid);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Incomplete/Unknown FSLeyes labels were not rejected.');

% Source change after START fails, even when proposed CSV appears valid.
cfg=rmfield(cfg,'FSLeyesExport');
auto3=fullfile(root,'sub-103','ses-01','rest', ...
    'ic_auto_selection','IC_auto_checker.csv');
fid=fopen(auto3,'a');fprintf(fid,'\n');fclose(fid);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Auto source content change was not detected.');
assert(~isfile(fullfile(root,'sub-103','ses-01','rest', ...
    'ic_auto_selection','IC_manual_checker.csv')), ...
    'Failed safety tests unexpectedly published an IC checker.');

% Nonflagged scans require separate audited discretionary authorization.
cfg.Action='start';cfg.ScanKey=keys(4);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Unflagged discretionary review bypass detected.');

% A recorded defer/unresolved review must not be staged as a new pending
% decision: the immutable log requires deliberate reconciliation first.
L4=readtable(log,'FileType','text','Delimiter','\t','TextType','string');
L4.review_status(3)="reviewed_unresolved";
writetable(L4,log,'FileType','text','Delimiter','\t');
cfg.ScanKey=keys(3); cfg.Action='start';
logHash=local_sha(log);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true; end
assert(failed && strcmp(local_sha(log),logHash), ...
    'A deferred decision was restaged or changed without reconciliation.');

% A deliberately unchanged FSLeyes export is a real human review, not CSV.
cfg.ScanKey=keys(5);cfg.Action='start';
cfg=rmfield(cfg,intersect(fieldnames(cfg), ...
    {'StageDirectory','ConfirmCommit','ConfirmManualChanges','ReviewerID'}));
S5=cicada_group_review_stage(cfg);
export5=fullfile(S5.StageDirectory,'reviewed_any_name.txt');
fid=fopen(export5,'w');
fprintf(fid,'/example/melodic\n1, Signal, False\n2, Unclassified noise, True\n3, Signal, False\n[]\n');
fclose(fid);
cfg.Action='preview';cfg.StageDirectory=S5.StageDirectory;
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Empty rejected list incorrectly accepted despite Noise label.');
fid=fopen(export5,'w');
fprintf(fid,'/example/melodic\n1, Signal, False\n2, Unclassified noise, True\n3, Signal, False\n[2]\n');
fclose(fid);
P5=cicada_group_review_stage(cfg);
assert(P5.ChangedCount==0 && P5.ProposedSource=="FSLeyes");
% A changed CSV cannot silently override unchanged native evidence.
C5=readtable(S5.StagedCSV);C5.SignalLabel(1)=0;writetable(C5,S5.StagedCSV);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed,'Edited CSV vs unchanged native export conflict missed.');
copyfile(fullfile(S5.StageDirectory,'CICADA_AUTO_REFERENCE.csv'),S5.StagedCSV,'f');
% Bind approval to exact raw evidence, not just the normalized labels.
cfg.Action='commit';cfg.ConfirmCommit=true;cfg.ReviewerID='synthetic_tester';
cfg.ExpectedProposalFingerprint=char(P5.ProposalFingerprint);
fid=fopen(export5,'a');fprintf(fid,'\n');fclose(fid);
failed=false;
try, cicada_group_review_stage(cfg); catch,failed=true;end
assert(failed && ~isfile(fullfile(S5.StageDirectory,'CICADA_APPROVAL_PROPOSAL.csv')), ...
    'Raw input change after preview was not rejected before publication.');
cfg.Action='preview';P5=cicada_group_review_stage(cfg);
cfg.Action='commit';cfg.ExpectedProposalFingerprint=char(P5.ProposalFingerprint);
C5=cicada_group_review_stage(cfg);
assert(C5.Committed && C5.ProposedSource=="FSLeyes");
eventDir=char(C5.Finalization.EventDirectory);
receipt=jsondecode(fileread(fullfile(eventDir,'review_event.json')));
assert(strcmp(receipt.ReviewInputSource,'FSLeyes') && ...
    strcmp(local_sha(fullfile(eventDir,'approved_input_fsleyes_labels.txt')),local_sha(export5)));
assert(~isfile(fullfile(root,'sub-105','ses-01','rest','ic_auto_selection','IC_manual_checker.csv')));
fprintf('PASS: native export discovery, ambiguity, conflict, raw evidence and unchanged attribution.\n');

% A prior Auto acceptance can be intentionally superseded, not silently.
r=struct('Action','start','GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',log,'ScanKey',keys(1),'ReviewWorkspaceRoot',W,'LaunchViewer',false);
priorHash=local_sha(log);
failed=false;
try, cicada_group_review_stage(r); catch,failed=true;end
assert(failed && strcmp(local_sha(log),priorHash),'Implicit re-review was accepted.');
r.AllowReReview=true;r.ReReviewReason='Reassess IC2 after cohort inspection';
% Old Manual artifacts (including partial ones) must block even Auto re-review.
partial=fullfile(root,'sub-101','ses-01','rest','ic_manual_selection');
mkdir(partial); fid=fopen(fullfile(partial,'partial.txt'),'w');fclose(fid);
failed=false;
try, cicada_group_review_stage(r); catch,failed=true;end
assert(failed && strcmp(local_sha(log),priorHash),'Partial Manual result was ignored.');
rmdir(partial,'s');
S6=cicada_group_review_stage(r);
assert(S6.ReReview && strcmp(local_sha(log),priorHash) && ~isfile(manual1));
a=readtable(S6.StagedCSV);a.SignalLabel(2)=1;writetable(a,S6.StagedCSV);
r=rmfield(r,{'AllowReReview','ReReviewReason'}); % authorization from manifest
r.Action='preview';r.StageDirectory=S6.StageDirectory;
P6=cicada_group_review_stage(r);
assert(P6.ReReview && P6.ChangedCount==1 && strcmp(local_sha(log),priorHash));
r.Action='commit';r.ConfirmCommit=true;r.ConfirmManualChanges=true;
r.ReviewerID='synthetic_reviewer_2';r.ExpectedProposalFingerprint=char(P6.ProposalFingerprint);
C6=cicada_group_review_stage(r);
assert(C6.Committed && isfile(manual1) && strcmp(local_sha(auto1),autoHash));
prior=readtable(C6.Finalization.BackupLog,'FileType','text','Delimiter','\t','TextType','string');
assert(prior.review_status(1)=="reviewed_auto_accepted");
receipt6=jsondecode(fileread(fullfile(C6.Finalization.EventDirectory,'review_event.json')));
assert(receipt6.ReReview && strcmp(receipt6.ReReviewReason,'Reassess IC2 after cohort inspection'));
now=readtable(log,'FileType','text','Delimiter','\t','TextType','string');
assert(now.review_status(1)=="reviewed_manual_pending");
failed=false;
try, cicada_group_review_stage(r); catch,failed=true;end
assert(failed,'A previously approved re-review was committed twice.');
r.Action='start';r.ScanKey=keys(2);r.AllowReReview=true;r.ReReviewReason='Try pending Manual';
failed=false;
try, cicada_group_review_stage(r); catch,failed=true;end
assert(failed,'Manual pending generation was overwritten by Auto re-review.');
fprintf('PASS: intentional Auto re-review, prior audit preservation, partial Manual guard and duplicate refusal.\n');

fprintf(['PASS: staged review no-write, explicit Auto acceptance, ', ...
    'approved changed labels, audit, duplicate/unflagged guards.\n']);
end

function h=local_sha(path)
fid=fopen(path,'rb');assert(fid>=0);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,65536,'*uint8');if isempty(b),break;end
    d.update(b);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function local_cleanup(folder)
if isfolder(folder), rmdir(folder,'s'); end
end
