function test_cicada_group_review_finalize_optional_notes()
% Synthetic MATLAB smoke test. No FSL, no Manual image processing.
base=tempname;
mkdir(base);
cleaner=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group'); mkdir(G);
root=fullfile(base,'cicada'); mkdir(root);
keys=["sub-136/ses-01/rest";"sub-160/ses-01/rest";"sub-161/ses-01/rest"];
flags=logical([1;1;0]);
T=table(["136";"160";"161"],["01";"01";"01"], ...
    ["rest";"rest";"rest"],flags,~flags, ...
    'VariableNames',{'subject','session','task', ...
    'cicada_outliers','image_keep'});
Group_QC=struct('final_qc_table',T);
for i=1:3
    Group_QC.Provenance.Runs(i)=struct('Subject',char(T.subject(i)), ...
       'Session','01','Task','rest'); %#ok<AGROW>
    taskDir=fullfile(root,char("sub-"+T.subject(i)),'ses-01','rest');
    mkdir(taskDir);mkdir(fullfile(taskDir,'ic_auto_selection'));
    a=table((1:3)',[1;0;1], ...
       'VariableNames',{'PotentialICs','SignalLabel'});
    writetable(a,fullfile(taskDir,'ic_auto_selection','IC_auto_checker.csv'));
    if i<=2
        m=a;
        m.SignalLabel(i)=1-m.SignalLabel(i);
        writetable(m,fullfile(taskDir,'ic_auto_selection','IC_manual_checker.csv'));
    end
end
save(fullfile(G,'group_qc.mat'),'Group_QC');
L=table(keys,["pending";"pending";"pending"], ...
    ["";"";""],["";"";""],["";"";""],["";"";""],["";"";""], ...
    'VariableNames',{'scan_key','review_status','final_source_stage', ...
    'manual_change_reason','reviewer_id','reviewed_on','notes'});
log=fullfile(base,'review_log.tsv');
writetable(L,log,'FileType','text','Delimiter','\t');
cfg=struct('GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',log,'ScanKeys',keys(1:2), ...
    'ReviewerID','synthetic_tester','ReviewNotes', ...
    ["Synthetic IC 1 spatial review";"Synthetic IC 2 spatial review"], ...
    'ConfirmManualChanges',true);
pre=cicada_group_review_finalize(cfg);
assert(~pre.Committed && ~isfolder(fullfile(base,'review_event_snapshots')));

% Missing explicit human approval MUST fail closed.
bad=cfg;bad.ConfirmManualChanges=false;
failed=false;
try
    cicada_group_review_finalize(bad);
catch
    failed=true;
end
assert(failed,'Missing approval should fail.');

% Notes are optional: the review event records exact label changes.
cfg=rmfield(cfg,'ReviewNotes');
cfg.Action='commit';
post=cicada_group_review_finalize(cfg);
assert(post.Committed && isfile(post.BackupLog));
updated=readtable(log,'FileType','text','Delimiter','\t','TextType','string');
assert(all(updated.review_status(1:2)=="reviewed_manual_pending"));
assert(updated.review_status(3)=="pending");
reason=updated.manual_change_reason(1:2);
assert(all(ismissing(reason) | strlength(strip(string(reason)))==0));
stage=updated.final_source_stage(1:2);
assert(all(ismissing(stage) | strlength(strip(string(stage)))==0));
R=cicada_group_review_queue(struct('GroupDir',G, ...
    'CicadaRoot',root,'ReviewLogFile',log));
assert(R.Summary.FlaggedAwaitingReview==0);
assert(R.Summary.ManualExecutionPending==2);
assert(height(R.PendingAction)==2);

% Repeating the commit must not rewrite already recorded decisions.
failed=false;
try
    cicada_group_review_finalize(cfg);
catch
    failed=true;
end
assert(failed,'Duplicate review sign-off should fail.');
fprintf('PASS: review sign-off with optional notes, snapshots, pending Manual.\n');
end

function local_cleanup(path)
if isfolder(path), rmdir(path,'s'); end
end
