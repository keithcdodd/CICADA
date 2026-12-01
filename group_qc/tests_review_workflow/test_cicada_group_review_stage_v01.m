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
    "sub-103/ses-01/rest";"sub-104/ses-01/rest"];
flags=logical([1;1;1;0]);
T=table(["101";"102";"103";"104"],repmat("01",4,1), ...
    repmat("rest",4,1),flags,~flags, ...
    'VariableNames',{'subject','session','task', ...
    'cicada_outliers','image_keep'});
Group_QC=struct('final_qc_table',T);
for k=1:4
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
L=table(keys,repmat("pending",4,1),repmat("",4,1), ...
    repmat("",4,1),repmat("",4,1),repmat("",4,1), ...
    repmat("",4,1), ...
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
S=cicada_group_review_stage(cfg);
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
export=fullfile(S3.StageDirectory,'CICADA_FSLeyes_export.txt');
fid=fopen(export,'w');
fprintf(fid,'%s\n','/example/melodic');
fprintf(fid,'1, Signal, False\n');
fprintf(fid,'2, Signal, False\n');
fprintf(fid,'3, Signal, False\n');
fprintf(fid,'[]\n');
fclose(fid);
cfg.Action='preview'; cfg.StageDirectory=S3.StageDirectory;
cfg.FSLeyesExport=export;
P3=cicada_group_review_stage(cfg);
assert(P3.ChangedCount==1 && P3.ProposedSource=="FSLeyes" && ...
    P3.Proposed.IC==2, 'Valid FSLeyes export was not recognized.');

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
