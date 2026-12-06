function test_cicada_group_attempt_checkpoint
% Synthetic checkpoint lifecycle and real cache-helper verification.
root=tempname; mkdir(root); c=onCleanup(@()rmdir(root,'s')); %#ok<NASGU>
G=fullfile(root,'attempt'); mkdir(G);
assert(cicada_group_attempt_checkpoint('source',G)); % legacy strict
cicada_group_attempt_checkpoint('start',G);
assert(~cicada_group_attempt_checkpoint('source',G));
% Actual per-scan cache record, without an archival cohort bundle yet.
p=fullfile(root,'dependency.txt'); fid=fopen(p,'w'); fprintf(fid,'original'); fclose(fid);
D=struct('Schema','cicada_group_scan_qc_dependencies_v02', ...
    'Paths',struct('FuncMask',p,'CleanedGroupBOLD',p, ...
    'CompareGroupBOLD',p,'OriginalGroupBOLD',p), ...
    'Code',struct(),'Demographics',table(), ...
    'SamplingRequested',2,'MATLABVersion',version);
C=struct('GroupDir',G,'ScanKey','sub-test_ses-01_task-rest','Dependencies',D);
names={'group_qc_table','group_compare_qc_table','group_orig_qc_table', ...
    'group_qc_corrs_table','group_compare_qc_corrs_table','group_orig_qc_corrs_table'};
for k=1:numel(names), C.Tables.(names{k})=table([1;2],'VariableNames',{'value'}); end
C.Products=struct('DataMask',p,'DataSignalMask','','SignalNoiseOverlap','', ...
    'SupportProducts',struct());
cicada_group_scan_qc_cache_v01('save',C);
C.RequireArchivedCheckpoint=true;
R=cicada_group_scan_qc_cache_v01('lookup',C); assert(~R.Hit);
C.RequireArchivedCheckpoint=cicada_group_attempt_checkpoint('source',G);
R=cicada_group_scan_qc_cache_v01('lookup',C); assert(R.Hit && isequal(R.Tables,C.Tables));
fid=fopen(p,'a'); fprintf(fid,'changed'); fclose(fid);
R=cicada_group_scan_qc_cache_v01('lookup',C); assert(~R.Hit);
% A present archive (even incomplete) restores the stricter requirement.
bundle=[G '_per_scan_qc_checkpoints']; mkdir(bundle);
assert(cicada_group_attempt_checkpoint('source',G));
failed=false; try, cicada_group_attempt_checkpoint('complete',G); catch, failed=true; end
assert(failed && isfile(fullfile(G,'group_qc_attempt_incomplete.json')));
% Marker completion does not validate actual bundle contents: the producer
% calls its independent bundle verification before this lifecycle helper.
for f={fullfile(G,'group_qc.mat'),fullfile(G,'group_qc_provenance.json'), ...
        fullfile(bundle,'checkpoint_manifest.mat')}
    fid=fopen(f{1},'w'); fclose(fid);
end
cicada_group_attempt_checkpoint('complete',G);
assert(cicada_group_attempt_checkpoint('source',G));
assert(~isfile(fullfile(G,'group_qc_attempt_incomplete.json')));
fprintf('PASS: interrupted Group scan-cache reuse, dependency rejection, strict completed-source policy.\n');
end
