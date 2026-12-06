function O = cicada_group_manual_batch(cfg)
% CICADA_GROUP_MANUAL_BATCH  Execute only explicitly approved pending Manual work.
% Use the public review workflow actions manual_batch_preflight / manual_batch_run.
% Sequential by design: the shared authoritative review TSV has one writer.
% Stop on any failure; completed scans remain recorded and are skipped on restart.
% An interrupted individual execution is NOT silently overwritten or accepted.
assert(isstruct(cfg) && isscalar(cfg) && ...
    all(isfield(cfg,{'GroupDir','CicadaRoot','ReviewLogFile','Action'})), ...
    'Missing Manual batch configuration.');
action=char(string(cfg.Action));
assert(ismember(action,{'manual_batch_preflight','manual_batch_run'}), ...
    'Invalid Manual batch action.');
runBatch=strcmp(action,'manual_batch_run');
if runBatch
    assert(isfield(cfg,'ConfirmRun') && isequal(cfg.ConfirmRun,true), ...
        'Set ConfirmRun=true after reviewing the Manual batch preflight.');
end
base=struct('GroupDir',cfg.GroupDir,'CicadaRoot',cfg.CicadaRoot, ...
    'ReviewLogFile',cfg.ReviewLogFile);
if isfield(cfg,'CompareTag'),base.CompareTag=cfg.CompareTag;end
R=cicada_group_review_queue(base);
Q=R.Queue;
if isfield(cfg,'ScanKeys') && ~isempty(cfg.ScanKeys)
    keys=string(cfg.ScanKeys(:));
    assert(all(~ismissing(keys) & strlength(keys)>0) && ...
        numel(unique(keys))==numel(keys),'Invalid Manual batch scan keys.');
    [tf,ix]=ismember(keys,Q.scan_key);
    assert(all(tf),'Manual batch scan missing from Group QC.');
    Q=Q(ix,:);
    assert(all(ismember(Q.review_status, ...
        ["reviewed_manual_pending","reviewed_manual_applied","manual_applied"])), ...
        'Selected scans must have an approved Manual decision or applied status.');
end
pending=Q(Q.manual_execution_pending,:);
O=struct('Action',string(action),'Pending',pending, ...
    'AlreadyApplied',Q(ismember(Q.review_status, ...
        ["reviewed_manual_applied","manual_applied"]),:), ...
    'PreflightPassed',false,'ExecutedKeys',strings(0,1),'Completed',false);
fprintf('Manual batch: %d pending, %d already applied (skipped).\n', ...
    height(pending),height(O.AlreadyApplied));
% Check every intended scan before ANY scientific output is written.
for i=1:height(pending)
    m=base;m.ScanKey=pending.scan_key(i);m.Action='preflight';
    local_no_unresolved_attempt(m);
    cicada_group_manual_execute(m);
end
O.PreflightPassed=true;
if ~runBatch,return;end
for i=1:height(pending)
    m=base;m.ScanKey=pending.scan_key(i);m.Action='run';m.ConfirmRun=true;
    try
        local_no_unresolved_attempt(m);
        result=cicada_group_manual_execute(m);
        assert(result.Executed && result.Verified, ...
            'Manual runner did not confirm successful verified execution.');
        O.ExecutedKeys(end+1,1)=m.ScanKey;
    catch ME
        fprintf(2,['Manual batch stopped at %s. Earlier applied statuses remain. ', ...
            'Inspect the failed scan and execution event before resuming.\n'],char(m.ScanKey));
        rethrow(ME);
    end
end
O.Completed=true;
fprintf('PASS: Manual batch completed; %d newly applied.\n',numel(O.ExecutedKeys));
end

function local_no_unresolved_attempt(cfg)
% Never let the convenience batch create a second ambiguous execution event.
% A human must use existing-output verification or reconcile a failed run.
base=fullfile(fileparts(char(string(cfg.ReviewLogFile))),'manual_execution_events');
if ~isfolder(base),return;end
parts=split(string(cfg.ScanKey),'/');
assert(numel(parts)==3,'Invalid scan key.');
suffix="_"+extractAfter(parts(1),"sub-")+"_"+extractAfter(parts(2),"ses-")+"_"+parts(3);
D=dir(fullfile(base,'manual_*'));
for j=1:numel(D)
    if ~D(j).isdir || ~endsWith(string(D(j).name),suffix),continue;end
    folder=fullfile(D(j).folder,D(j).name);
    % Even a partial event folder without a valid started receipt warrants
    % inspection. Do not overwrite existing work to make resumption easier.
    assert(isfile(fullfile(folder,'execution_verified.json')), ...
        'Unresolved prior Manual execution for %s: %s. Inspect before resuming.', ...
        char(cfg.ScanKey),folder);
end
end
