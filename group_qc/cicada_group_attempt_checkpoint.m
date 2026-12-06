function requireArchive = cicada_group_attempt_checkpoint(action,groupDir)
% Small lifecycle marker for a checkpoint-enabled Group QC attempt.
% An explicit interrupted source may reuse individually verified scan
% records before the final cohort checkpoint bundle exists. This does not
% authorize reuse of cohort outliers, manifests, or partially written files.
% The source attempt must be stopped and must remain at its original path.
assert(isfolder(groupDir),'Missing Group attempt directory.');
canonical=char(java.io.File(char(string(groupDir))).getCanonicalPath());
p=fullfile(canonical,'group_qc_attempt_incomplete.json');
requireArchive=true;
switch char(string(action))
    case 'start'
        assert(~isfile(p),'Attempt marker already exists.');
        record=struct('Schema','CICADA_Group_QC_Attempt_v01', ...
            'GroupDirectory',canonical,'StartedLocal',datestr(now,30));
        tmp=tempname(canonical);
        cleanup=onCleanup(@()local_remove(tmp)); %#ok<NASGU>
        fid=fopen(tmp,'w'); assert(fid>=0,'Cannot write attempt marker.');
        count=fprintf(fid,'%s\n',jsonencode(record));
        closed=fclose(fid); assert(count>0 && closed==0,'Cannot finish attempt marker.');
        [ok,msg]=movefile(tmp,p); assert(ok,'Cannot publish attempt marker: %s',msg);
    case 'source'
        if ~isfile(p), return; end % completed and legacy sources stay strict
        R=jsondecode(fileread(p));
        assert(isstruct(R) && isscalar(R) && all(isfield(R,{'Schema','GroupDirectory'})) && ...
            strcmp(R.Schema,'CICADA_Group_QC_Attempt_v01') && ...
            strcmp(R.GroupDirectory,canonical),'Invalid or relocated Group attempt marker.');
        % If the final archive was created (or final Group QC exists), do
        % not downgrade to the partial-source assurance, even if corrupt.
        requireArchive=isfolder([canonical '_per_scan_qc_checkpoints']) || ...
            isfile(fullfile(canonical,'group_qc.mat'));
    case 'complete'
        assert(isfile(p),'Missing Group attempt marker.');
        assert(isfile(fullfile(canonical,'group_qc.mat')) && ...
            isfile(fullfile(canonical,'group_qc_provenance.json')) && ...
            isfile(fullfile([canonical '_per_scan_qc_checkpoints'],'checkpoint_manifest.mat')), ...
            'Cannot complete Group attempt before QC and checkpoint publication.');
        delete(p);
    otherwise
        error('Unknown Group attempt checkpoint action.');
end
end
function local_remove(p)
if isfile(p), delete(p); end
end
