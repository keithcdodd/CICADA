function test_cicada_group_review_queue()
% Synthetic test. All directories created under tempdir and deleted afterward.
% Does not call FSL or run Manual CICADA.
base=tempname;
mkdir(base);
cleanup=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
group=fullfile(base,'group'); mkdir(group);
root=fullfile(base,'cicada'); mkdir(root);
sub={'136';'160';'161'};
ses={'01';'01';'01'};
tasks={'rest';'rest';'rest'};
flags=logical([1;1;0]);
T=table(sub,ses,tasks,flags,~flags,[1;0;0],[1;0;0], ...
    'VariableNames',{'subject','session','task','cicada_outliers', ...
    'image_keep','high_retained_motion','improvement_screen_failed'});
Group_QC.final_qc_table=T;
% Legacy CSV omits this active spectral flag, while group_qc.mat retains it.
% Queue must not silently drop this reason for a flagged acquisition.
Group_QC.low_boldfreq_highfreq_ratio=logical([0;1;0]);
for i=1:3
    Group_QC.Provenance.Runs(i)=struct( ...
        'Subject',sub{i},'Session',ses{i},'Task',tasks{i}); %#ok<AGROW>
    taskDir=fullfile(root,['sub-' sub{i}],['ses-' ses{i}],tasks{i});
    mkdir(taskDir); mkdir(fullfile(taskDir,'ic_auto_selection'));
    A=table((1:3)',[1;0;1], ...
        'VariableNames',{'PotentialICs','SignalLabel'});
    writetable(A,fullfile(taskDir,'ic_auto_selection','IC_auto_checker.csv'));
end
save(fullfile(group,'group_qc.mat'),'Group_QC');

% A prepared CSV alone is not proof of a completed review.
manualDir=fullfile(root,'sub-136','ses-01','rest','ic_auto_selection');
M=table([3;1;2],[1;0;0], ...
    'VariableNames',{'PotentialICs','SignalLabel'});
writetable(M,fullfile(manualDir,'IC_manual_checker.csv'));

log=table(["sub-136/ses-01/rest";"sub-160/ses-01/rest"], ...
    ["pending";"reviewed_auto_accepted"], ...
    'VariableNames',{'scan_key','review_status'});
logFile=fullfile(base,'reviews.tsv');
writetable(log,logFile,'FileType','text','Delimiter','\t');

cfg=struct('GroupDir',group,'CicadaRoot',root,'ReviewLogFile',logFile);
R=cicada_group_review_queue(cfg);
assert(R.ReadOnly && R.Summary.GroupProcessed==3);
assert(R.Summary.Outliers==2 && R.Summary.FlaggedAwaitingReview==1);
assert(R.Summary.FlaggedWithChangedManualLabels==1);
assert(R.Queue.changed_ic_count(1)==1);
assert(R.Queue.changed_ic_ids(1)=="1");
assert(R.Queue.manual_checker_state(2)=="not_prepared");
assert(R.Queue.review_complete(2));
assert(~R.Queue.review_complete(1));
assert(R.Queue.outlier_reasons(1)== ...
    "high_retained_motion|improvement_screen_failed");
assert(R.Queue.outlier_reasons(2)=="low_boldfreq_highfreq_ratio", ...
    'Legacy spectral-only outlier reason was silently omitted.');

% Scoped authoritative calls retain exact row evidence and do not scan
% unrelated checker directories. Preserve requested ordering.
[small,paths,h]=cicada_group_review_queue(cfg,true,R.Queue.scan_key([2 1]));
assert(~small.ScopeIsFullCohort && R.ScopeIsFullCohort);
assert(isequaln(small.Queue,R.Queue([2 1],:)) && numel(paths)==2 && strlength(string(h))==64);
local_expect_fail(@()cicada_group_review_queue(cfg,true,"sub-999/ses-01/rest"));
local_expect_fail(@()cicada_group_review_queue(cfg,true,repmat(R.Queue.scan_key(1),2,1)));

% Validate fail-closed when classification IDs are invalid.
M.PotentialICs=[3;3;2];
writetable(M,fullfile(manualDir,'IC_manual_checker.csv'));
R2=cicada_group_review_queue(cfg);
assert(R2.Summary.InvalidFlaggedCheckers==1);
assert(R2.Queue.manual_checker_state(1)=="invalid_checker");

% Legacy launch must be rejected before opening an editable Manual checker.
% A caller cannot redefine 'pending' as completed.
origLog=fileread(logFile);
origManual=fileread(fullfile(manualDir,'IC_manual_checker.csv'));
launch=cfg; launch.Action='launch'; launch.ScanKey='sub-136/ses-01/rest';
local_expect_fail(@()cicada_group_review_queue(launch));
override=cfg; override.CompletedStatuses=["pending";"reviewed_auto_accepted"];
local_expect_fail(@()cicada_group_review_queue(override));
assert(strcmp(origLog,fileread(logFile)) && ...
    strcmp(origManual,fileread(fullfile(manualDir,'IC_manual_checker.csv'))), ...
    'Rejected launch/override changed authoritative files.');

% Deferred/unresolved signoff is neither completed nor stage-ready.
log.review_status(1)="reviewed_unresolved";
writetable(log,logFile,'FileType','text','Delimiter','\t');
R3=cicada_group_review_queue(cfg);
assert(R3.Summary.FlaggedAwaitingReview==0 && ...
    R3.Summary.FlaggedUnresolved==1 && ...
    R3.Summary.ActionRequired==1 && ...
    ~R3.Queue.review_complete(1) && ...
    R3.Queue.review_unresolved(1) && ...
    ~R3.Queue.review_needed(1));

% An unknown disposition must not disappear from the review queue.
log.review_status(1)="invented_review_status";
writetable(log,logFile,'FileType','text','Delimiter','\t');
local_expect_fail(@()cicada_group_review_queue(cfg));

fprintf('PASS: synthetic review queue, label mapping, statuses, legacy bypass blocked.\n');
end

function local_expect_fail(f)
failed=false;
try, f(); catch, failed=true; end
assert(failed,'Expected a guarded queue action to fail.');
end

function local_cleanup(path)
if isfolder(path), rmdir(path,'s'); end
end
