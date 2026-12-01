function test_cicada_group_review_methods_summary_v01()
% Synthetic, atlas-independent, no MRI or FSL. MATLAB execution required.
% Verifies denominators, distinct flags/source/review states, no writes,
% virtual Group-input caveat, status rejection and log-source contradiction.
root=tempname();
mkdir(root);
cleanup=onCleanup(@()local_rmdir(root)); %#ok<NASGU>
subject=["102";"136";"160"];
session=repmat("01",3,1);
task=repmat("rest",3,1);
cicada_outliers=logical([0;1;0]);
image_keep=~cicada_outliers;
manually_adjusted=logical([0;1;0]);
T=table(subject,session,task,cicada_outliers,image_keep, ...
    manually_adjusted);
Group_QC=struct('final_qc_table',T,'Provenance', ...
    struct('Configuration',struct('TaskName','rest'), ...
    'GroupSelection',struct('OnlyVirtualQCSelection',true)));
save(fullfile(root,'group_qc.mat'),'Group_QC');
scan_key=["sub-102/ses-01/rest";"sub-136/ses-01/rest"; ...
    "sub-160/ses-01/rest"];
review_status=["reviewed_auto_accepted";"reviewed_manual_applied";"pending"];
final_source_stage=["Auto";"Manual";""];
reviewer_id=["tester";"tester";""];
L=table(scan_key,review_status,final_source_stage,reviewer_id);
logFile=fullfile(root,'review_log.tsv');
writetable(L,logFile,'FileType','text','Delimiter','\t');
before=dir(root);
O=cicada_group_review_methods_summary_v01(struct('GroupDir',root, ...
    'ReviewLogFile',logFile));
after=dir(root);
assert(isequal(string({before.name}),string({after.name})), ...
    'Methods summary unexpectedly created or removed a file.');
assert(O.ReadOnly && ~O.ReviewerEventsIndependentlyVerified && ...
    O.Counts.QCProcessed==3 && O.Counts.AutomaticallyFlaggedCurrent==1 && ...
    O.Counts.RecordedSelectedForGroupICA==2 && ...
    O.Counts.SelectedManualSource==1 && ...
    O.Counts.HumanReviewRecorded==2 && ...
    O.Counts.HumanAcceptedAuto==1 && ...
    O.Counts.HumanChangedManualApplied==1 && ...
    O.Counts.HumanChangedManualPending==0 && ...
    O.Counts.FlaggedAwaitingHumanReview==0 && ...
    O.GroupICAInputStatus=="virtual_qc_only");
assert(contains(O.MethodsDraft,'do not establish denoising effectiveness'), ...
    'Methods language is missing its scientific limitation.');

% The public workflow must expose the SAME read-only Methods facts,
% without generating another report or touching the authoritative log.
beforeAction=dir(root);
W=cicada_group_review_workflow(struct('Action','methods_preview', ...
    'GroupDir',root,'CicadaRoot',root,'ReviewLogFile',logFile));
afterAction=dir(root);
assert(W.Action=="methods_preview" && W.Result.ReadOnly && ...
    W.Result.Counts.QCProcessed==O.Counts.QCProcessed && ...
    isequal(W.Result.MethodsDraft,O.MethodsDraft) && ...
    isequal(string({beforeAction.name}),string({afterAction.name})), ...
    'Workflow Methods preview is not identical/read-only.');

L.review_status(3)="reviewed_unresolved";
writetable(L,logFile,'FileType','text','Delimiter','\t');
D=cicada_group_review_methods_summary_v01(struct('GroupDir',root, ...
    'ReviewLogFile',logFile));
assert(D.Counts.HumanReviewRecorded==2 && ...
    D.Counts.HumanUnresolved==1 && ...
    D.Counts.FlaggedAwaitingHumanReview==0 && ...
    D.Counts.ActionRequired==1, ...
    'Deferred signoff incorrectly counted as resolved.');

% Legacy completed statuses are counted but not silently classified as
% approved Auto or applied Manual in the publication Methods draft.
L.review_status(3)="completed";
writetable(L,logFile,'FileType','text','Delimiter','\t');
B=cicada_group_review_methods_summary_v01(struct('GroupDir',root, ...
    'ReviewLogFile',logFile));
assert(B.Counts.HumanReviewRecorded==3 && ...
    B.Counts.LegacyCompletedUnspecified==1 && ...
    B.Counts.HumanAcceptedAuto==1 && ...
    contains(B.MethodsDraft,'1 legacy completed records'), ...
    'Legacy completed decisions were assigned an unsupported source.');

% Manual-pending means labels were approved, not that Manual images have
% been verified and selected in the saved Group QC table.
L.review_status(3)="reviewed_manual_pending";
T.manually_adjusted(3)=true;
Group_QC.final_qc_table=T;
save(fullfile(root,'group_qc.mat'),'Group_QC');
writetable(L,logFile,'FileType','text','Delimiter','\t');
local_expect_fail(@()cicada_group_review_methods_summary_v01( ...
    struct('GroupDir',root,'ReviewLogFile',logFile)));
T.manually_adjusted(3)=false;
Group_QC.final_qc_table=T;
save(fullfile(root,'group_qc.mat'),'Group_QC');

L.review_status(3)="invented_status";
writetable(L,logFile,'FileType','text','Delimiter','\t');
local_expect_fail(@()cicada_group_review_methods_summary_v01( ...
    struct('GroupDir',root,'ReviewLogFile',logFile)));
L.review_status(3)="pending";
L.final_source_stage(2)="Auto";
writetable(L,logFile,'FileType','text','Delimiter','\t');
local_expect_fail(@()cicada_group_review_methods_summary_v01( ...
    struct('GroupDir',root,'ReviewLogFile',logFile)));
fprintf('PASS: read-only Methods counts, separate statuses, source guards.\n');
end

function local_expect_fail(f)
failed=false;
try
    f();
catch
    failed=true;
end
assert(failed,'Expected malformed synthetic log to be rejected.');
end

function local_rmdir(p)
if isfolder(p),rmdir(p,'s');end
end
