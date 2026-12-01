function test_cicada_group_review_workflow()
% Synthetic public-entrypoint test. No FSL and no study files modified.
base=tempname;
mkdir(base);
cleanup=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group');mkdir(G);
root=fullfile(base,'cicada');mkdir(root);
keys=["sub-136/ses-01/rest";"sub-160/ses-01/rest";"sub-161/ses-01/rest"];
flag=logical([1;1;0]);
T=table(["136";"160";"161"],["01";"01";"01"], ...
    ["rest";"rest";"rest"],flag,~flag, ...
    'VariableNames',{'subject','session','task', ...
    'cicada_outliers','image_keep'});
Group_QC=struct('final_qc_table',T);
for i=1:3
    Group_QC.Provenance.Runs(i)=struct('Subject',char(T.subject(i)), ...
        'Session','01','Task','rest'); %#ok<AGROW>
    scan=fullfile(root,char("sub-"+T.subject(i)),'ses-01','rest');
    mkdir(scan);mkdir(fullfile(scan,'ic_auto_selection'));
    a=table((1:3)',[1;0;1], ...
       'VariableNames',{'PotentialICs','SignalLabel'});
    writetable(a,fullfile(scan,'ic_auto_selection','IC_auto_checker.csv'));
    if i<=2
        m=a;
        m.SignalLabel(i)=1-m.SignalLabel(i);
        writetable(m,fullfile(scan,'ic_auto_selection','IC_manual_checker.csv'));
    end
end
save(fullfile(G,'group_qc.mat'),'Group_QC');
L=table(keys,repmat("pending",3,1),repmat("",3,1), ...
    repmat("",3,1),repmat("",3,1),repmat("",3,1),repmat("",3,1), ...
    'VariableNames',{'scan_key','review_status','final_source_stage', ...
      'manual_change_reason','reviewer_id','reviewed_on','notes'});
logPath=fullfile(base,'review_log.tsv');
writetable(L,logPath,'FileType','text','Delimiter','\t');

cfg=struct('GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',logPath,'Action','status');
O=cicada_group_review_workflow(cfg);
assert(O.Result.Summary.FlaggedAwaitingReview==2);

cfg.Action='finalize_preview';
cfg.ScanKeys=keys(1:2);
cfg.ReviewerID='test_reviewer';
cfg.ConfirmManualChanges=true;
A=cicada_group_review_workflow(cfg);
assert(~A.Result.Committed);

cfg.Action='finalize';
failed=false;
try
    cicada_group_review_workflow(cfg);
catch
    failed=true;
end
assert(failed,'Finalization without ConfirmFinalize must be refused.');

cfg.ConfirmFinalize=true;
B=cicada_group_review_workflow(cfg);
assert(B.Result.Committed);

cfg.Action='status';
C=cicada_group_review_workflow(cfg);
assert(height(C.Result.Pending)==0 && ...
    C.Result.Summary.ManualExecutionPending==2, ...
    'Approved-but-unprocessed Manual scans must remain pending.');

fprintf('PASS: integrated status/preview/sign-off with optional notes and Manual pending.\n');
end

function local_cleanup(path)
if isfolder(path), rmdir(path,'s'); end
end
