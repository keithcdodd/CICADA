function test_cicada_group_review_commit_rollback_v01()
% Test-only synthetic publication failure; touches no real QC or BOLD.
% Unix/macOS: read-only log directory forces writetable to fail AFTER the
% approved checker has been created. Audit snapshots live in a separately
% writable subdirectory. Checks rollback and later clean retry.
assert(isunix, 'This filesystem-permission failure test requires Unix/macOS.');
base=tempname;
mkdir(base);
cleanup=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group'); mkdir(G);
root=fullfile(base,'cicada'); mkdir(root);
logDir=fullfile(base,'log'); mkdir(logDir);
eventRoot=fullfile(logDir,'review_event_snapshots'); mkdir(eventRoot);
workspace=fullfile(base,'workspace'); mkdir(workspace);
key="sub-101/ses-01/rest";
p=fullfile(root,'sub-101','ses-01','rest');
mkdir(p); mkdir(fullfile(p,'ic_auto_selection'));
A=table((1:3)',[1;0;1],(11:13)', ...
    'VariableNames',{'PotentialICs','SignalLabel','AssessmentMetric'});
auto=fullfile(p,'ic_auto_selection','IC_auto_checker.csv');
writetable(A,auto);
noise=fullfile(p,'ic_auto_selection','auto_noise_dist_ICs.csv');
fid=fopen(noise,'w'); assert(fid>=0); fprintf(fid,'2\n'); fclose(fid);
T=table("101","01","rest",true,false, ...
    'VariableNames',{'subject','session','task','cicada_outliers','image_keep'});
Group_QC=struct('final_qc_table',T,'Provenance', ...
    struct('Runs',struct('Subject','101','Session','01', ...
    'Task','rest','ICSelectionFile',noise)));
save(fullfile(G,'group_qc.mat'),'Group_QC');
L=table(key,"pending","","","","","", ...
    'VariableNames',{'scan_key','review_status','final_source_stage', ...
    'manual_change_reason','reviewer_id','reviewed_on','notes'});
logFile=fullfile(logDir,'review_log.tsv');
writetable(L,logFile,'FileType','text','Delimiter','\t');
initialHash=local_sha(logFile);
manual=fullfile(p,'ic_auto_selection','IC_manual_checker.csv');

cfg=struct('GroupDir',G,'CicadaRoot',root, ...
    'ReviewLogFile',logFile,'ScanKey',key, ...
    'ReviewWorkspaceRoot',workspace,'LaunchViewer',false, ...
    'Action','start');
S=cicada_group_review_stage(cfg);
M=readtable(S.StagedCSV); M.SignalLabel(2)=1;
writetable(M,S.StagedCSV);
cfg.Action='preview'; cfg.StageDirectory=S.StageDirectory;
P=cicada_group_review_stage(cfg);
assert(P.ChangedCount==1);
cfg.Action='commit'; cfg.ReviewerID='synthetic_tester';
cfg.ConfirmCommit=true; cfg.ConfirmManualChanges=true;

% Keep eventRoot writable and remove only write permissions on its parent.
% This prevents log temporary-file creation after checker publication.
[ok,msg]=fileattrib(logDir,'-w','a');
assert(ok, 'Cannot make synthetic log parent read-only: %s',msg);
restore=onCleanup(@()fileattrib(logDir,'+w','a')); %#ok<NASGU>
probe=fullfile(logDir,'prohibited_probe.txt');
fid=fopen(probe,'w');
if fid>=0
    fclose(fid); delete(probe);
    error('Read-only fixture not enforced: refusing a misleading rollback PASS.');
end
failed=false;
try
    cicada_group_review_stage(cfg);
catch ME
    failed=true;
    assert(~contains(ME.message,'Cannot snapshot') && ...
        ~contains(ME.message,'Failed to create event'), ...
        'Failure occurred before the intended publish boundary: %s',ME.message);
end
assert(failed,'Expected the review-log publication to fail.');
assert(~isfile(manual) && strcmp(local_sha(logFile),initialHash), ...
    'Rollback failed: unapproved checker persisted or log changed.');
L2=readtable(logFile,'FileType','text','Delimiter','\t','TextType','string');
assert(L2.review_status(1)=="pending", ...
    'A failed commit must leave the authoritative decision pending.');

% Restore permissions and start a new staged session after the failed one.
[ok,msg]=fileattrib(logDir,'+w','a');
assert(ok,'Cannot restore synthetic log permissions: %s',msg);
clear restore
cfg.Action='start';
cfg=rmfield(cfg,intersect(fieldnames(cfg), ...
    {'StageDirectory','ReviewerID','ConfirmCommit','ConfirmManualChanges'}));
S2=cicada_group_review_stage(cfg);
M=readtable(S2.StagedCSV); M.SignalLabel(2)=1;
writetable(M,S2.StagedCSV);
cfg.Action='preview'; cfg.StageDirectory=S2.StageDirectory;
P2=cicada_group_review_stage(cfg); assert(P2.ChangedCount==1);
cfg.Action='commit';cfg.ReviewerID='synthetic_tester';
cfg.ConfirmCommit=true;cfg.ConfirmManualChanges=true;
C=cicada_group_review_stage(cfg);
assert(C.Committed && isfile(manual), ...
    'Retry after a failed publication should succeed with a fresh stage.');
L3=readtable(logFile,'FileType','text','Delimiter','\t','TextType','string');
assert(L3.review_status(1)=="reviewed_manual_pending" && ...
    strcmp(local_sha(auto),local_sha(fullfile( ...
    S2.StageDirectory,'CICADA_AUTO_REFERENCE.csv'))), ...
    'Successful retry did not preserve source and decision identities.');
fprintf('PASS: forced post-checker publication failure rolled back; fresh retry committed.\n');
end

function h=local_sha(path)
fid=fopen(path,'rb'); assert(fid>=0);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,65536,'*uint8'); if isempty(b),break; end
    d.update(b);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function local_cleanup(p)
if isfolder(p), rmdir(p,'s'); end
end
