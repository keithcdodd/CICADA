function test_cicada_group_review_disposition_v01()
% Synthetic audit/state-transition tests. No images or study log accessed.
base=tempname;mkdir(base);
cleanup=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group');mkdir(G);
root=fullfile(base,'cicada');mkdir(root);
logDir=fullfile(base,'review_log');mkdir(logDir);
keys=["sub-101/ses-01/rest";"sub-102/ses-01/rest"; ...
    "sub-103/ses-01/rest"];
flag=logical([1;1;0]);
T=table(["101";"102";"103"],repmat("01",3,1), ...
    repmat("rest",3,1),flag,~flag,false(3,1), ...
    'VariableNames',{'subject','session','task','cicada_outliers', ...
    'image_keep','manually_adjusted'});
Group_QC=struct('final_qc_table',T);
for i=1:3
    scan=fullfile(root,char("sub-"+T.subject(i)),'ses-01','rest');
    mkdir(scan);mkdir(fullfile(scan,'ic_auto_selection'));
    auto=table((1:3)',[1;0;1],(11:13)', ...
        'VariableNames',{'PotentialICs','SignalLabel','AssessmentMetric'});
    writetable(auto,fullfile(scan,'ic_auto_selection','IC_auto_checker.csv'));
    selected=fullfile(scan,'ic_auto_selection','auto_noise_dist_ICs.csv');
    fid=fopen(selected,'w');fprintf(fid,'2\n');fclose(fid);
    Group_QC.Provenance.Runs(i)=struct( ...
        'Subject',char(T.subject(i)),'Session','01','Task','rest', ...
        'ICSelectionFile',selected); %#ok<AGROW>
end
save(fullfile(G,'group_qc.mat'),'Group_QC');
L=table(keys,repmat("pending",3,1),repmat("",3,1), ...
    repmat("",3,1),repmat("",3,1),repmat("",3,1), ...
    repmat("",3,1),'VariableNames',{'scan_key','review_status', ...
    'final_source_stage','manual_change_reason','reviewer_id', ...
    'reviewed_on','notes'});
log=fullfile(logDir,'review_log.tsv');
writetable(L,log,'FileType','text','Delimiter','\t');
Ghash=local_sha(fullfile(G,'group_qc.mat'));
auto1=fullfile(root,'sub-101','ses-01','rest', ...
    'ic_auto_selection','IC_auto_checker.csv');
autoBytes=fileread(auto1);
autoHash=local_sha(auto1);

cfg=struct('Action','defer_preview','GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',log,'ScanKey',keys(1), ...
    'ReviewerID','synthetic_tester', ...
    'Reason','Uncertain whether the spatial pattern is neuronal; defer.');
initial=local_sha(log);
P=cicada_group_review_workflow(cfg);
assert(~P.Result.Committed && P.Result.NewStatus=="reviewed_unresolved" && ...
    strcmp(local_sha(log),initial) && ...
    ~isfolder(fullfile(logDir,'review_event_snapshots')), ...
    'Defer preview unexpectedly wrote data.');

% No unconfirmed commit or missing preview hashes may change status.
cfg.Action='defer';
local_reject(@()cicada_group_review_workflow(cfg),'Missing defer confirmation');
assert(strcmp(local_sha(log),initial));
cfg.ConfirmDefer=true;
local_reject(@()cicada_group_review_workflow(cfg),'Missing preview hashes');

% A stale Auto content hash is a source conflict, even without label edits.
cfg=local_expected(cfg,P.Result);
fid=fopen(auto1,'a');fprintf(fid,'\n');fclose(fid);
local_reject(@()cicada_group_review_workflow(cfg),'Stale Auto fingerprint');
assert(strcmp(local_sha(log),initial));
fid=fopen(auto1,'w');fwrite(fid,autoBytes,'char');fclose(fid);
assert(strcmp(local_sha(auto1),autoHash));

% Committed defer: real reason, author, prior log and source snapshots.
D=cicada_group_review_workflow(cfg);
assert(D.Result.Committed && ...
    D.Result.NewStatus=="reviewed_unresolved", ...
    'Deferral did not commit the expected unresolved status.');
L1=local_log(log);
assert(L1.review_status(1)=="reviewed_unresolved" && ...
    L1.reviewer_id(1)=="synthetic_tester" && ...
    strlength(L1.notes(1))>=12);
J=jsondecode(fileread(fullfile(char(D.Result.EventDirectory), ...
    'review_event.json')));
assert(strcmp(J.Schema,'cicada_group_review_disposition_event_v01') && ...
    strcmp(J.PreviousLogSHA256,initial) && ...
    strcmp(J.ProposedNewLogSHA256,local_sha(log)) && ...
    strcmp(local_sha(fullfile(char(D.Result.EventDirectory), ...
    'review_log_BEFORE.tsv')),initial) && ...
    strcmp(local_sha(fullfile(char(D.Result.EventDirectory), ...
    'auto_checker.csv')),autoHash) && ...
    strcmp(local_sha(fullfile(G,'group_qc.mat')),Ghash), ...
    'Deferral event lacked verifiable source/snapshot chain.');

q=cfg;q.Action='status';
S=cicada_group_review_workflow(q);
assert(S.Result.Summary.FlaggedUnresolved==1 && ...
    S.Result.Summary.FlaggedAwaitingReview==1 && ...
    S.Result.Summary.ManualExecutionPending==0, ...
    'Deferred review must not count as completed or Manual-pending.');
M=cicada_group_review_methods_summary_v01(struct( ...
    'GroupDir',G,'ReviewLogFile',log));
assert(M.Counts.HumanUnresolved==1 && ...
    M.Counts.HumanReviewRecorded==0 && ...
    M.Counts.FlaggedAwaitingHumanReview==1, ...
    'Methods summary conflated deferred and completed decisions.');

% An unresolved case cannot silently enter staging or be deferred twice.
q.Action='review';q.ScanKey=keys(1);q.LaunchViewer=false;
local_reject(@()cicada_group_review_workflow(q),'Staging deferred review');
local_reject(@()cicada_group_review_workflow(cfg),'Duplicate deferral');

% Reconsider is a separate explicitly approved log event, not history edit.
q=cfg;q.Action='reconsider_preview';
q.Reason='New information permits a fresh staged visual review.';
q=rmfield(q,{'ConfirmDefer','ExpectedGroupSHA256', ...
    'ExpectedLogSHA256','ExpectedAutoSHA256','ExpectedSelectionSHA256'});
% A corrupted historical deferral receipt must not authorize reopening.
receiptAuto=fullfile(char(D.Result.EventDirectory),'auto_checker.csv');
receiptBytes=fileread(receiptAuto);
fid=fopen(receiptAuto,'a');fprintf(fid,'\n');fclose(fid);
local_reject(@()cicada_group_review_workflow(q), ...
    'Tampered historical deferral snapshot');
fid=fopen(receiptAuto,'w');fwrite(fid,receiptBytes,'char');fclose(fid);
assert(strcmp(local_sha(receiptAuto),autoHash));
previous=local_sha(log);
P2=cicada_group_review_workflow(q);
assert(P2.Result.NewStatus=="pending" && ...
    strcmp(local_sha(log),previous),'Reconsider preview wrote data.');
q.Action='reconsider';q=local_expected(q,P2.Result);
local_reject(@()cicada_group_review_workflow(q),'Missing reconsider confirmation');
q.ConfirmReconsider=true;
% A modified log between preview and approval must fail.
L2=local_log(log);
L2.notes(2)="Synthetic intervening log note change";
writetable(L2,log,'FileType','text','Delimiter','\t');
local_reject(@()cicada_group_review_workflow(q),'Stale log fingerprint');
% No rollback of another author's change; take a fresh preview receipt.
q.Action='reconsider_preview';q=rmfield(q, ...
    {'ExpectedGroupSHA256','ExpectedLogSHA256', ...
    'ExpectedAutoSHA256','ExpectedSelectionSHA256'});
P3=cicada_group_review_workflow(q);
q.Action='reconsider';q=local_expected(q,P3.Result);
R=cicada_group_review_workflow(q);
assert(R.Result.Committed && ...
    R.Result.PreviousStatus=="reviewed_unresolved" && ...
    strcmp(local_sha(fullfile(G,'group_qc.mat')),Ghash) && ...
    strcmp(local_sha(auto1),autoHash));
L3=local_log(log);
assert(L3.review_status(1)=="pending" && ...
    strlength(L3.final_source_stage(1))==0, ...
    'Reconsideration did not safely reopen to pending.');
J2=jsondecode(fileread(fullfile(char(R.Result.EventDirectory), ...
    'review_event.json')));
assert(strcmp(J2.PreviousLogSHA256, ...
    char(P3.Result.ExpectedLogSHA256)) && ...
    strcmp(J2.ProposedNewLogSHA256,local_sha(log)), ...
    'Reconsideration receipt does not bind the new log to its precursor.');
local_reject(@()cicada_group_review_workflow(q),'Duplicate reconsideration');

% Now, and ONLY now, a fresh staged reviewer is allowed to start.
q=struct('Action','review','GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',log,'ScanKey',keys(1),'LaunchViewer',false, ...
    'ReviewWorkspaceRoot',fullfile(base,'staging'));
A=cicada_group_review_workflow(q);
assert(isfolder(A.Result.StageDirectory) && ...
    ~isfile(fullfile(root,'sub-101','ses-01','rest', ...
    'ic_auto_selection','IC_manual_checker.csv')));

% Unflagged scans, short/template reasons and non-pending statuses fail.
q=cfg;q.Action='defer_preview';q.ScanKey=keys(3);
local_reject(@()cicada_group_review_workflow(q),'Unflagged disposition');
q.ScanKey=keys(2);q.Reason='short';
local_reject(@()cicada_group_review_workflow(q),'Insufficient reason');
q.Reason='REPLACE WITH PLACEHOLDER RATIONALE';
local_reject(@()cicada_group_review_workflow(q),'Template reason');
q.ScanKey=keys(1);q.Reason='Attempt to defer a reopened pending scan.';
% This would now be allowed, so do not commit; preview only.
Q=cicada_group_review_workflow(q);
assert(~Q.Result.Committed);

fprintf(['PASS: defer/reconsider preview, explicit approval, ', ...
    'source hashes, event chain, status counts, and safe restaging.\n']);
end

function c=local_expected(c,p)
names={'ExpectedGroupSHA256','ExpectedLogSHA256', ...
    'ExpectedAutoSHA256','ExpectedSelectionSHA256'};
for k=1:numel(names),c.(names{k})=char(p.(names{k}));end
end
function L=local_log(path)
L=readtable(path,'FileType','text','Delimiter','\t','TextType','string');
cols={'scan_key','review_status','final_source_stage', ...
    'manual_change_reason','reviewer_id','reviewed_on','notes'};
for k=1:numel(cols)
    c=cols{k};L.(c)=string(L.(c));
    L.(c)(ismissing(L.(c)))="";
end
end
function local_reject(f,label)
failed=false;
try,f();catch,failed=true;end
assert(failed,'Expected rejection not observed: %s.',label);
end
function h=local_sha(path)
fid=fopen(path,'rb');assert(fid>=0);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,1048576,'*uint8');if isempty(b),break;end
    d.update(b);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end
function local_cleanup(path)
if isfolder(path),rmdir(path,'s');end
end
