function O = cicada_group_manual_execute(cfg)
% CICADA_GROUP_MANUAL_EXECUTE Guarded Manual CICADA from recorded review.
% Development v0.2. Run ONE scan at a time; never overwrite prior Manual.
% cfg: GroupDir, CicadaRoot, ReviewLogFile, ScanKey.
% Action='preflight' (default), 'run', or 'verify_existing' (no reprocessing).
% Optional CompareTag defaults to '8p'. Existing fmriprep_manual_CICADA
% does the scientific processing; this helper never edits IC labels.

required={'GroupDir','CicadaRoot','ReviewLogFile','ScanKey'};
assert(isstruct(cfg) && isscalar(cfg) && all(isfield(cfg,required)), ...
    'Missing Manual execution configuration.');
act='preflight';
if isfield(cfg,'Action') && ~isempty(cfg.Action)
    act=lower(char(string(cfg.Action)));
end
assert(ismember(act,{'preflight','run','verify_existing'}), ...
    'Action must be preflight, run, or verify_existing.');
compareTag='8p';
if isfield(cfg,'CompareTag') && ~isempty(cfg.CompareTag)
    compareTag=char(string(cfg.CompareTag));
end
assert(ismember(compareTag,{'6p','8p','9p','12p','16p','18p', ...
    '24p','28p','30p','32p','36p'}),'Invalid comparison tag.');
key=string(cfg.ScanKey);
assert(isscalar(key) && strlength(key)>0,'Provide exactly one ScanKey.');
queueCfg=rmfield(cfg,intersect(fieldnames(cfg), ...
    {'ScanKey','Action','ConfirmRun','ConfirmVerifyExisting','CompareTag'}));
[R,~,groupHash]=cicada_group_review_queue(queueCfg,true,key);
qix=find(R.Queue.scan_key==key);
assert(numel(qix)==1,'Scan absent/ambiguous in frozen Group cohort.');
Q=R.Queue(qix,:);
assert(Q.review_status=="reviewed_manual_pending", ...
    'Review must have been explicitly recorded as reviewed_manual_pending.');
assert(Q.manual_checker_state=="labels_changed" && Q.changed_ic_count>0, ...
    'Manual checker must have genuine approved changes.');
if ~strcmp(act,'verify_existing')
    assert(~Q.manual_artifacts_present, ...
        'Existing Manual products detected; use verify_existing after inspection.');
end
parts=regexp(char(key),'^sub-([^/]+)/ses-([^/]+)/(.+)$','tokens','once');
assert(~isempty(parts),'Invalid scan key.');
sub=parts{1}; ses=parts{2}; task=parts{3};
p=char(Q.task_directory);
cleaned = fullfile(p,'cleaned');
auto=fullfile(p,'ic_auto_selection','IC_auto_checker.csv');
manual=fullfile(p,'ic_auto_selection','IC_manual_checker.csv');
mel=fullfile(p,'melodic');
assert(isfile(auto) && isfile(manual) && isfolder(mel), ...
    'Missing Auto, Manual checker, or existing MELODIC folder.');
decisionFile=fullfile(p,'ic_auto_selection','DecisionVariables_Auto.mat');
mixFile=fullfile(mel,'melodic_mix');
assert(isfile(mixFile) && isfile(decisionFile), ...
    'Original MELODIC/Auto decision identity evidence is missing.');
autoOutputs = cicada_find_files( ...
    fullfile(p,'cleaned','*CICADA*auto*.nii.gz'));
assert(numel(autoOutputs)==1, ...
    'Expected exactly one original Auto CICADA cleaned image.');
original=load(decisionFile,'output_dir','subject_id','session_id', ...
    'task_id','Results');
% Auto CICADA may have run through another filesystem mount.
% Require the same scan identity, not the same absolute root.
assert(isfield(original,'output_dir') && ...
    ~isempty(original.output_dir), ...
    'Auto decision MAT is missing its recorded output path.');

savedPath = strrep(char(string(original.output_dir)), '\', '/');
savedPath = regexprep(savedPath, '/+$', '');

expectedSuffix = ['/', char(key)];

assert(endsWith(savedPath, expectedSuffix), ...
    'Auto decision MAT references a different scan.');

if ~strcmp(savedPath, strrep(p, '\', '/'))
    fprintf('Using current filesystem path for the same scan.\n');
end
assert(isfield(original,'subject_id') && isfield(original,'session_id') && ...
    isfield(original,'task_id') && ...
    strcmp(regexprep(char(string(original.subject_id)),'^sub-',''),sub) && ...
    strcmp(regexprep(char(string(original.session_id)),'^ses-',''),ses) && ...
    strcmp(char(string(original.task_id)),task), ...
    'Auto decision MAT has mismatched scan identity.');
assert(isfield(original,'Results') && ...
    isfield(original.Results,'IC_checker_table'), ...
    'Original Auto decision MAT lacks its IC checker table.');
originalChecker=original.Results.IC_checker_table;
autoChecker=readtable(auto);
[matchedAuto,autoOrder]=ismember(double(originalChecker.PotentialICs), ...
    double(autoChecker.PotentialICs));
assert(all(matchedAuto) && ...
    all(double(originalChecker.SignalLabel)==double(autoChecker.SignalLabel(autoOrder))), ...
    'Auto checker CSV no longer matches its producing decision MAT.');
assert(size(readmatrix(mixFile),2)==height(originalChecker), ...
    'Auto checker IC count differs from original MELODIC mixing matrix.');

% Verify we are running the EXACT checker saved at explicit human sign-off.
base=fullfile(fileparts(char(string(cfg.ReviewLogFile))), ...
    'review_event_snapshots');
assert(isfolder(base),'Missing human review snapshot directory.');
events=dir(fullfile(base,'review_*','review_event.json'));
matching=0;
autoHash=local_sha(auto);
manualHash=local_sha(manual);
for k=1:numel(events)
    try
        e=jsondecode(fileread(fullfile(events(k).folder,events(k).name)));
        names=string(e.Keys(:));
        ix=find(names==key);
        if numel(ix)~=1, continue; end
        if strcmp(string(e.NewStatuses(ix)),"reviewed_manual_pending") && ...
           (Q.cicada_outlier || ...
             (isfield(e,'DiscretionaryReview') && ...
              isequal(e.DiscretionaryReview,true) && ...
              isfield(e,'DiscretionaryReason') && ...
              strlength(strip(string(e.DiscretionaryReason)))>0)) && ...
           strcmpi(char(string(e.AutoSHA256{ix})),autoHash) && ...
           strcmpi(char(string(e.ManualSHA256{ix})),manualHash) && ...
           strcmpi(char(string(e.GroupQCSHA256)),groupHash)
            matching=matching+1;
        end
    catch
        % Ignore malformed/unrelated event, but require exactly one match.
    end
end
assert(matching==1, ...
    'No unique human-approved, content-matched IC checker snapshot exists.');
assert(strcmp(autoHash,local_sha(auto)) && strcmp(manualHash,local_sha(manual)), ...
    'Approved checker changed during event lookup.');

outDir=fullfile(p,'ic_manual_selection');
if ~strcmp(act,'verify_existing')
    if isfolder(outDir)
        entries=dir(outDir); entries=entries(~ismember({entries.name},{'.','..'}));
        assert(isempty(entries), ...
            'Existing Manual selection products detected: never silently overwrite.');
    end
    bolds=cicada_find_files(fullfile(cleaned,'*CICADA*manual*.nii.gz'));
    assert(isempty(bolds),'Manual cleaned image already exists: do not overwrite.');
end
assert(exist('fmriprep_manual_CICADA','file')==2, ...
    'CICADA Manual wrapper not found on MATLAB path.');
wrapper=which('fmriprep_manual_CICADA');
O=struct('Action',act,'ScanKey',key, ...
    'ManualChecker',string(manual),'ChangedICs',Q.changed_ic_ids, ...
    'Wrapper',string(wrapper),'CompareTag',string(compareTag), ...
    'Executed',false,'Verified',false);
if strcmp(act,'preflight')
    fprintf('PREFLIGHT PASS: %s; changed ICs %s. No processing performed.\n', ...
        char(key),char(Q.changed_ic_ids));
    return
end
% Recheck the authoritative Group bytes at the execution boundary, rather
% than once per historical event. No assumption of concurrent-writer safety.
assert(strcmp(groupHash,local_sha(fullfile(char(string(cfg.GroupDir)),'group_qc.mat'))), ...
    'Group QC changed during Manual preflight; inspect and retry.');
assert(strcmp(autoHash,local_sha(auto)) && strcmp(manualHash,local_sha(manual)), ...
    'Approved checkers changed during Manual preflight.');
if strcmp(act,'verify_existing')
    assert(isfield(cfg,'ConfirmVerifyExisting') && ...
        isequal(cfg.ConfirmVerifyExisting,true), ...
        'Set ConfirmVerifyExisting=true after inspecting existing products.');
    [folder,record]=local_existing_execution(cfg,key,manual,auto,wrapper,compareTag);
else
assert(isfield(cfg,'ConfirmRun') && isequal(cfg.ConfirmRun,true), ...
    'Set ConfirmRun=true only after inspecting the preflight and backup.');

% Record source snapshot BEFORE processing. Do not retry automatically on
% a partial pipeline failure; recovery requires explicit inspection.
eventRoot=fullfile(fileparts(char(string(cfg.ReviewLogFile))), ...
    'manual_execution_events');
if ~isfolder(eventRoot), mkdir(eventRoot); end
folder=fullfile(eventRoot, ...
    ['manual_',datestr(now,'yyyymmdd_HHMMSSFFF'),'_',sub,'_',ses,'_',task]);
assert(~isfolder(folder),'Manual execution event collision.');
[ok,msg]=mkdir(folder);
assert(ok,'Cannot create Manual execution event: %s',msg);
[ok,msg]=copyfile(manual,fullfile(folder,'approved_manual_checker.csv'));
assert(ok,'Could not freeze Manual checker: %s',msg);
[ok,msg]=copyfile(auto,fullfile(folder,'original_auto_checker.csv'));
assert(ok,'Could not freeze Auto checker: %s',msg);
record=struct('Schema','cicada_manual_execution_v02', ...
    'ScanKey',char(key),'SourceGroupQC',char(string(cfg.GroupDir)), ...
    'ApprovedManualSHA256',local_sha(manual), ...
    'OriginalAutoSHA256',local_sha(auto), ...
    'WrapperPath',wrapper,'WrapperSHA256',local_sha(wrapper), ...
    'CompareTag',compareTag, ...
    'StartedLocal',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'), ...
    'Status','started');
local_json(fullfile(folder,'execution_started.json'),record);

oldPwd=pwd;
restore=onCleanup(@()cd(oldPwd)); %#ok<NASGU>
% Existing wrapper deliberately handles direct-data support products, FSL,
% matched original MELODIC, nonaggressive removal, QC, and sidecars.
fmriprep_manual_CICADA(char(string(cfg.CicadaRoot)),sub,ses,task, ...
    manual,compareTag);
end % verify_existing never calls the Manual CICADA wrapper.

bolds = cicada_find_files( ...
    fullfile(cleaned,'*CICADA*manual*.nii.gz'));
assert(numel(bolds)==1,'Manual wrapper did not produce one cleaned BOLD.');
assert(isfile(fullfile(outDir,'manual_noise_dist_ICs.csv')) && ...
       isfile(fullfile(outDir,'compare_manual_cleaning.csv')) && ...
       isfile(fullfile(outDir,'DecisionVariables_Manual.mat')), ...
       'Manual outputs incomplete; inspect execution event; log stays pending.');
cleanFile=fullfile(bolds(1).folder,bolds(1).name);
sidecar=regexprep(cleanFile,'\.nii\.gz$','.json');
assert(isfile(sidecar),'Manual provenance JSON missing; log stays pending.');
J=jsondecode(fileread(sidecar));
assert(isfield(J,'Pipeline') && isstruct(J.Pipeline) && ...
    isfield(J.Pipeline,'Stage') && ...
    strcmp(string(J.Pipeline.Stage),'ManualCICADA'), ...
    'Manual BOLD sidecar does not attest ManualCICADA.');
% Check scientific label identity of the produced Manual classification,
% not just that a Manual-looking file happened to be created.
sourceTable=readtable(manual);
productChecker=fullfile(outDir,'IC_manual_checker.csv');
assert(isfile(productChecker),'Manual selection checker missing.');
productTable=readtable(productChecker);
assert(all(ismember({'PotentialICs','SignalLabel'}, ...
    productTable.Properties.VariableNames)) && ...
    height(sourceTable)==height(productTable), ...
    'Manual product classification does not match approved component set.');
[matched,order]=ismember(double(sourceTable.PotentialICs), ...
    double(productTable.PotentialICs));
assert(all(matched) && all(double(sourceTable.SignalLabel)== ...
    double(productTable.SignalLabel(order))), ...
    'Manual output checker disagrees with approved SignalLabels.');
expectedNoise=sort(double(sourceTable.PotentialICs(sourceTable.SignalLabel==0)));
actualNoise=readmatrix(fullfile(outDir,'manual_noise_dist_ICs.csv'));
assert(isequal(expectedNoise(:),sort(actualNoise(:))), ...
    'Manual removed noise IC list disagrees with approved labels.');
assert(strcmp(local_sha(manual),record.ApprovedManualSHA256), ...
    'Manual checker changed since execution sign-off; log stays pending.');
cleanHash=local_sha(cleanFile);
sideHash=local_sha(sidecar);

% Preserve prior log and mark Manual applied ONLY after required products
% exist. The external original Manual pipeline is not automatically rerun.
logPath=char(string(cfg.ReviewLogFile));
oldHash=local_sha(logPath);
L=readtable(logPath,'FileType','text','Delimiter','\t','TextType','string');
L.scan_key=string(L.scan_key);
L.review_status=string(L.review_status);
L.final_source_stage=string(L.final_source_stage);
ix=find(string(L.scan_key)==key);
assert(numel(ix)==1 && ...
    string(L.review_status(ix))=="reviewed_manual_pending", ...
    'Review log changed during Manual processing; requires reconciliation.');
L.review_status(ix)="reviewed_manual_applied";
L.final_source_stage(ix)="Manual";
[ok,msg]=copyfile(logPath,fullfile(folder,'review_log_BEFORE.tsv'));
assert(ok,'Could not back up pre-Manual log: %s',msg);
assert(strcmp(local_sha(logPath),oldHash), ...
    'Review log modified concurrently; refusing overwrite.');
tmp=[tempname(fileparts(logPath)),'.tsv'];
tmpCleanup=onCleanup(@()local_remove(tmp)); %#ok<NASGU>
writetable(L,tmp,'FileType','text','Delimiter','\t');
[ok,msg]=movefile(tmp,logPath,'f');
assert(ok,'Cannot publish completed Manual status: %s',msg);
record.Status='verified_manual_applied';
record.VerificationMode=act;
record.CompletedLocal=datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF');
record.ManualCleanedFile=cleanFile;
record.ManualCleanedSHA256=cleanHash;
record.ManualSidecarSHA256=sideHash;
record.UpdatedReviewLogSHA256=local_sha(logPath);
local_json(fullfile(folder,'execution_verified.json'),record);
O.Executed=strcmp(act,'run');
O.Verified=true;
O.CleanedFile=string(cleanFile);
O.ExecutionEvent=string(folder);
fprintf('VERIFIED %s Manual CICADA: %s; human log updated.\n', ...
    act,char(key));
end

function [folder,record]=local_existing_execution(cfg,key,manual,auto,wrapper,compareTag)
% Recover ONLY a prior runner attempt recorded before Manual processing.
eventRoot=fullfile(fileparts(char(string(cfg.ReviewLogFile))), ...
    'manual_execution_events');
assert(isfolder(eventRoot),'Manual execution event directory missing.');
events=dir(fullfile(eventRoot,'manual_*','execution_started.json'));
hits=strings(0,1);
manualHash=local_sha(manual);
autoHash=local_sha(auto);
wrapperHash=local_sha(wrapper);
for j=1:numel(events)
    eventDir=events(j).folder;
    try
        x=jsondecode(fileread(fullfile(eventDir,events(j).name)));
        if strcmp(string(x.ScanKey),key) && ...
           strcmp(string(x.SourceGroupQC),string(cfg.GroupDir)) && ...
           strcmp(string(x.CompareTag),string(compareTag)) && ...
           strcmpi(char(string(x.ApprovedManualSHA256)),manualHash) && ...
           strcmpi(char(string(x.OriginalAutoSHA256)),autoHash) && ...
           strcmpi(char(string(x.WrapperSHA256)),wrapperHash) && ...
           isfile(fullfile(eventDir,'approved_manual_checker.csv')) && ...
           isfile(fullfile(eventDir,'original_auto_checker.csv')) && ...
           strcmpi(local_sha(fullfile(eventDir,'approved_manual_checker.csv')),manualHash) && ...
           strcmpi(local_sha(fullfile(eventDir,'original_auto_checker.csv')),autoHash) && ...
           ~isfile(fullfile(eventDir,'execution_verified.json'))
            hits(end+1,1)=string(eventDir); %#ok<AGROW>
        end
    catch
        % Ignore unrelated/malformed events. A unique match is required.
    end
end
assert(numel(hits)==1, ...
    'Expected one approved unverified execution event; found %d.',numel(hits));
folder=char(hits(1));
record=jsondecode(fileread(fullfile(folder,'execution_started.json')));
end

function local_json(path,record)
fid=fopen(path,'w');
assert(fid>=0,'Cannot create event JSON: %s',path);
fwrite(fid,jsonencode(record),'char');
fclose(fid);
end

function h=local_sha(path)
assert(isfile(path),'Cannot hash absent file: %s',path);
fid=fopen(path,'rb');
assert(fid>=0,'Cannot read file for hashing: %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,1048576,'*uint8');
    if isempty(b), break; end
    d.update(b);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function local_remove(p)
if isfile(p), delete(p); end
end
