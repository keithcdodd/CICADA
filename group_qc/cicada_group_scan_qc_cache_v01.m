function R = cicada_group_scan_qc_cache_v01(action,cfg)
% CICADA_GROUP_SCAN_QC_CACHE_V01  Opt-in content-verified per-scan rows.
% Public helper name retained; record and dependency schema upgraded to v02
% for decompressed-NIfTI content fingerprints.
% 'lookup': read one previous scan record (per-scan misses never abort).
% 'save': atomically publish six raw QC tables and inputs for new run.
% Validation covers every named input/code file, optional-input presence,
% demographics, MATLAB version, and deterministic sampling contract.
% Changes to cohort roster/outlier thresholds/BIDS join/plots do NOT reuse
% final cohort results. Comparison/original prep and tstd remain recomputed.
assert(nargin==2 && isstruct(cfg) && isscalar(cfg),'Invalid scan cache call.');
action=char(string(action));
assert(any(strcmp(action,{'lookup','save'})),'Action must be lookup/save.');
assert(all(isfield(cfg,{'GroupDir','ScanKey','Dependencies'})), ...
    'Missing scan-cache parameters.');
groupDir=char(string(cfg.GroupDir));
scanKey=char(string(cfg.ScanKey));
assert(~isempty(regexp(scanKey, ...
    '^sub-[A-Za-z0-9_-]+_ses-[A-Za-z0-9_-]+_task-[A-Za-z0-9_-]+$', 'once')), ...
    'Unsafe scan cache key.');
recordDir=fullfile(groupDir,'per_scan_qc_cache');
recordFile=fullfile(recordDir,[scanKey '.mat']);
shaFile=[recordFile '.sha256'];
R=struct('Hit',false,'Reason','','RecordFile',string(recordFile), ...
    'SourceRecordSHA256',"",'Tables',struct(), ...
    'Products',struct(),'SamplingTruncated',false, ...
    'VerifiedDependencies',struct());
if strcmp(action,'lookup')
    try
        assert(isfile(recordFile) && isfile(shaFile), ...
            'Scan cache record or checksum absent.');
        storedHash=strtrim(fileread(shaFile));
        assert(strcmpi(cicada_task_glm_sha256(recordFile),storedHash), ...
            'Scan cache record checksum mismatch.');
        D=load(recordFile,'record');
        assert(isfield(D,'record'),'Malformed scan cache MAT.');
        old=D.record;
        assert(strcmp(old.Schema,'cicada_group_scan_qc_cache_v02') && ...
            strcmp(char(string(old.ScanKey)),scanKey), ...
            'Scan cache identity/schema mismatch.');
        assert(strcmp(char(string(old.Dependencies.Schema)), ...
            'cicada_group_scan_qc_dependencies_v02'), ...
            'Unsupported QC dependencies.');
        relocate=local_relocation_allowed(cfg);
        local_same_dep(old.Dependencies,cfg.Dependencies,relocate);
        if isfield(cfg,'RequireArchivedCheckpoint') && ...
                logical(cfg.RequireArchivedCheckpoint)
            local_verify_archived_scan(groupDir,scanKey,old.Tables);
        end
        assert(cfg.Dependencies.SamplingRequested<=old.Dependencies.SamplingRequested, ...
            'Cached correlation sample count is too small.');
        assert(isfield(old,'Tables') && isstruct(old.Tables) && ...
            isfield(old,'Products') && isstruct(old.Products), ...
            'Incomplete raw QC cache record.');
        needed={'DataMask','DataSignalMask','SignalNoiseOverlap','SupportProducts'};
        assert(all(isfield(old.Products,needed)) && ...
            isstruct(old.Products.SupportProducts), ...
            'Missing required scan-level product references.');
        products=old.Products;
        if relocate
            % A relocated dependency is content-verified above. Products
            % must be mapped by an unambiguous saved dependency role, NEVER
            % by filename, directory suffix, or a guessed mount prefix.
            products=local_relocate_products(products, ...
                old.Dependencies.Paths,cfg.Dependencies.Paths);
        end
        if isfield(cfg.Dependencies.Paths,'ConstrainedMask') && ...
                ~isempty(cfg.Dependencies.Paths.ConstrainedMask)
            assert(strcmp(char(string(products.DataMask)), ...
                char(string(cfg.Dependencies.Paths.ConstrainedMask))), ...
                'Cache product mask does not match current dependencies.');
        end
        local_verify_product_paths(products,cfg.Dependencies.Paths);
        names=local_names();
        for k=1:numel(names)
            name=names{k};
            assert(isfield(old.Tables,name) && istable(old.Tables.(name)), ...
                'Missing or non-table QC stage: %s',name);
        end
        T=old.Tables;
        for k=4:6
            name=names{k};
            n=min(height(T.(name)),cfg.Dependencies.SamplingRequested);
            T.(name)=T.(name)(1:n,:);
        end
        paths=cfg.Dependencies.Paths;
        T.group_qc_table=local_repath(T.group_qc_table,paths.CleanedGroupBOLD);
        T.group_compare_qc_table=local_repath(T.group_compare_qc_table,paths.CompareGroupBOLD);
        T.group_orig_qc_table=local_repath(T.group_orig_qc_table,paths.OriginalGroupBOLD);
        R.Hit=true;
        R.Reason='content verified';
        R.Tables=T;
        R.Products=products;
        R.SourceRecordSHA256=string(storedHash);
        R.SamplingTruncated=(cfg.Dependencies.SamplingRequested < ...
            old.Dependencies.SamplingRequested);
        % Freeze the CURRENT verified path identities for save-after-lookup.
        % Preserving old absolute paths here would fail the concurrency
        % check or publish stale paths in the new scan-cache record.
        R.VerifiedDependencies=local_rebind_verified(old.Dependencies, ...
            cfg.Dependencies);
    catch ME
        R.Hit=false;
        R.Reason=char(string(ME.identifier) + ": " + string(ME.message));
    end
    return
end
assert(isfield(cfg,'Tables') && isfield(cfg,'Products') && ...
    isstruct(cfg.Tables) && isstruct(cfg.Products), ...
    'Publishing QC cache requires raw tables and products.');
assert(isfolder(groupDir),'Missing Group output for QC cache.');
if ~isfolder(recordDir)
    [ok,msg]=mkdir(recordDir);
    assert(ok,'Cannot create per-scan QC cache: %s',msg);
end
assert(~isfile(recordFile) && ~isfile(shaFile), ...
    'Refusing to overwrite a scan QC cache record.');
names=local_names();
for k=1:numel(names)
    assert(isfield(cfg.Tables,names{k}) && istable(cfg.Tables.(names{k})), ...
        'Incomplete scan QC table bundle: %s',names{k});
end
% Validate all dependencies exist and hash them BEFORE publishing.
deps=local_capture(cfg.Dependencies);
if isfield(cfg,'ExpectedSnapshot') && ~isempty(fieldnames(cfg.ExpectedSnapshot))
    % Source inputs must still match the exact verified snapshot after
    % per-scan cache lookup; never attest stale rows to new input bytes.
    local_same_dep(cfg.ExpectedSnapshot,cfg.Dependencies,false);
end
record=struct('Schema','cicada_group_scan_qc_cache_v02', ...
    'ScanKey',scanKey,'Dependencies',deps,'Tables',cfg.Tables, ...
    'Products',cfg.Products,'ParentRecordSHA256',"", ...
    'Assurance','SIX_RAW_QC_TABLES_AND_CONTENT_FINGERPRINTS');
if isfield(cfg,'ParentRecordSHA256')
    record.ParentRecordSHA256=string(cfg.ParentRecordSHA256);
end
stageFile=[tempname(recordDir) '.mat']; stageSHA=tempname(recordDir);
writtenMat=false; writtenSHA=false;
try
    save(stageFile,'record','-v7');
    check=load(stageFile,'record');
    assert(isequaln(check.record.Tables,record.Tables), ...
        'QC table record serialization mismatch.');
    hash=cicada_task_glm_sha256(stageFile);
    fid=fopen(stageSHA,'w');
    assert(fid>=0,'Cannot write QC checksum.');
    count=fprintf(fid,'%s\n',hash);
    closed=fclose(fid);
    assert(count>0 && closed==0,'Cannot publish QC checksum.');
    assert(~isfile(recordFile) && ~isfile(shaFile), ...
        'QC cache destination appeared during write.');
    [ok,msg]=movefile(stageFile,recordFile);
    assert(ok,'Failed to publish QC cache MAT: %s',msg);
    writtenMat=true;
    [ok,msg]=movefile(stageSHA,shaFile);
    assert(ok,'Failed to publish QC cache checksum: %s',msg);
    writtenSHA=true;
    assert(strcmpi(cicada_task_glm_sha256(recordFile), ...
        strtrim(fileread(shaFile))),'Published QC cache hash mismatch.');
catch ME
    if isfile(stageFile), delete(stageFile); end
    if isfile(stageSHA), delete(stageSHA); end
    if writtenMat && isfile(recordFile), delete(recordFile); end
    if writtenSHA && isfile(shaFile), delete(shaFile); end
    rethrow(ME)
end
R.Hit=false;
R.Reason='new QC cache record published';
R.SourceRecordSHA256=string(hash);
end

function names=local_names()
names={'group_qc_table','group_compare_qc_table','group_orig_qc_table', ...
    'group_qc_corrs_table','group_compare_qc_corrs_table', ...
    'group_orig_qc_corrs_table'};
end

function T=local_repath(T,path)
if height(T)>0 && ismember('image_path',T.Properties.VariableNames)
    if iscell(T.image_path)
        T.image_path=repmat({char(string(path))},height(T),1);
    else
        T.image_path=repmat(string(path),height(T),1);
    end
end
end

function local_verify_archived_scan(groupDir,scanKey,rawTables)
% The pre-existing six-table checkpoint archive must also independently
% attest this scan. A corrupt archive file invalidates ONLY that scan.
bundle=[groupDir '_per_scan_qc_checkpoints'];
manifestFile=fullfile(bundle,'checkpoint_manifest.mat');
assert(isfile(manifestFile),'Source Group checkpoint manifest missing.');
D=load(manifestFile,'Manifest');
assert(isfield(D,'Manifest'),'Corrupt archival checkpoint manifest.');
M=D.Manifest;
assert(strcmp(char(string(M.Schema)),'cicada_group_scan_qc_manifest_v02'), ...
    'Unknown archival checkpoint schema.');
ids=string(M.ScanKeys);
parts=regexp(scanKey,'^sub-(.+)_ses-(.+)_task-(.+)$','tokens','once');
assert(numel(parts)==3,'Invalid scan key for checkpoint archive.');
archiveKey="sub-"+string(parts{1})+"/ses-"+string(parts{2})+"/"+string(parts{3});
idx=find(ids==archiveKey);
assert(isscalar(idx),'Missing/duplicate archival scan key.');
checkpointFile=fullfile(bundle,char(string(M.Files(idx))));
assert(isfile(checkpointFile) && ...
    strcmpi(cicada_task_glm_sha256(checkpointFile), ...
    char(string(M.FileSHA256(idx)))), ...
    'Archived per-scan checkpoint checksum mismatch.');
Z=load(checkpointFile,'checkpoint');
assert(isfield(Z,'checkpoint'),'Corrupt archival scan checkpoint.');
c=Z.checkpoint;
assert(strcmp(c.Schema,'cicada_group_scan_qc_bundle_v02') && ...
    string(c.ScanKey)==archiveKey && ...
    c.ProcessedRow==idx && ...
    isequal(string(c.SourceMAT_SHA256),string(M.SourceMAT_SHA256)), ...
    'Archived scan checkpoint identity/provenance mismatch.');
names=local_names();
for k=1:numel(names)
    name=names{k};
    assert(isfield(c.Tables,name) && ...
        isequaln(c.Tables.(name),rawTables.(name)), ...
        'Archived scan checkpoint differs from reusable QC rows: %s',name);
end
end

function local_verify_product_paths(products,paths)
% Every reused output reference must still be a source-task product whose
% bytes were captured in the current per-scan dependency fingerprint.
names={'DataMask','DataSignalMask','SignalNoiseOverlap'};
for k=1:numel(names)
    p=char(string(products.(names{k})));
    if isempty(p),continue;end
    assert(isfile(p),'Referenced cached QC product is missing: %s',p);
    found=false;
    keys=fieldnames(paths);
    for j=1:numel(keys)
        key=keys{j};
        if ~contains(key,'Inventory') && strcmp(char(string(paths.(key))),p)
            found=true;break
        end
    end
    assert(found,'Cached QC product path not covered by dependency contract.');
end
P=products.SupportProducts;
fields=fieldnames(P);
for k=1:numel(fields)
    field=fields{k};
    if any(strcmp(field,{'TaskDirectory','CICADAType'})),continue;end
    p=char(string(P.(field)));
    if isempty(p),continue;end
    key=['Product_' field];
    assert(isfield(paths,key) && strcmp(char(string(paths.(key))),p) && isfile(p), ...
        'Cached support product changed: %s',field);
end
end

function products=local_relocate_products(products,saved,current)
% Remap only old paths that are unambiguously and explicitly named in the
% previously verified dependency map; no string-prefix substitution.
fields={'DataMask','DataSignalMask','SignalNoiseOverlap'};
for i=1:numel(fields)
    key=fields{i};
    products.(key)=local_relocated_product(products.(key),saved,current);
end
P=products.SupportProducts;
keys=fieldnames(P);
for i=1:numel(keys)
    key=keys{i};
    if strcmp(key,'CICADAType'),continue;end
    if strcmp(key,'TaskDirectory')
        % TaskDirectory is a container, not a dependency file. Verify it
        % against the role-specific FuncMask before remapping it.
        oldFunc=char(string(saved.FuncMask.path));
        newFunc=char(string(current.FuncMask));
        assert(strcmp(char(string(P.(key))),fileparts(oldFunc)), ...
            'Archived support TaskDirectory does not match old FuncMask.');
        P.(key)=fileparts(newFunc);
        continue
    end
    P.(key)=local_relocated_product(P.(key),saved,current);
end
products.SupportProducts=P;
end

function newPath=local_relocated_product(oldPath,saved,current)
oldPath=char(string(oldPath));
newPath=oldPath;
if isempty(oldPath),return;end
keys=fieldnames(saved);
found=strings(0,1);
for i=1:numel(keys)
    key=keys{i};
    if contains(key,'Inventory'),continue;end
    if strcmp(char(string(saved.(key).path)),oldPath)
        found(end+1,1)=string(current.(key)); %#ok<AGROW>
    end
end
assert(~isempty(found) && numel(unique(found))==1, ...
    'Cached product has no unique current dependency identity: %s',oldPath);
newPath=char(found(1));
assert(isfile(newPath), ...
    'Relocated product is absent: %s',newPath);
end

function out=local_capture(deps)
assert(isstruct(deps) && isscalar(deps) && ...
    strcmp(deps.Schema,'cicada_group_scan_qc_dependencies_v02'), ...
    'Invalid QC dependency contract.');
out=deps;
out.Paths=local_hash_map(deps.Paths);
out.Code=local_hash_map(deps.Code);
end

function out=local_hash_map(M)
assert(isstruct(M) && isscalar(M),'Invalid QC file map.');
names=fieldnames(M); out=struct();
for k=1:numel(names)
    key=names{k}; raw=char(string(M.(key)));
    if isempty(raw)
        out.(key)=struct('path','','sha256','<ABSENT>', ...
            'algorithm','absent');
    elseif startsWith(key,'Support') || strcmp(key,'SelectionInventory')
        % Directory inventory values are plain text (not paths).
        if contains(key,'Inventory')
            out.(key)=struct('path',raw,'sha256','<DIRECTORY_INVENTORY>', ...
                'algorithm','directory_inventory');
        else
            assert(isfile(raw),'Missing dependency %s: %s',key,raw);
            out.(key)=local_file_entry(key,raw);
        end
    else
        assert(isfile(raw),'Missing dependency %s: %s',key,raw);
        out.(key)=local_file_entry(key,raw);
    end
end
end

function tf=local_relocation_allowed(cfg)
tf=false;
if isfield(cfg,'AllowRelocatedDependencies') && ...
        ~isempty(cfg.AllowRelocatedDependencies)
    value=cfg.AllowRelocatedDependencies;
    assert(islogical(value) && isscalar(value), ...
        'AllowRelocatedDependencies must be a scalar logical.');
    tf=value;
end
end

function verified=local_rebind_verified(saved,current)
% Called only after local_same_dep has verified every source/code byte.
% Preserve the verified content hashes and algorithms; ONLY update the
% location associated with each role. Rehashing here could accidentally
% certify new bytes which appeared after the cache lookup validation.
assert(strcmp(char(string(saved.Schema)), ...
    'cicada_group_scan_qc_dependencies_v02') && ...
    strcmp(char(string(current.Schema)), ...
    'cicada_group_scan_qc_dependencies_v02'), ...
    'Cannot rebind an unsupported QC dependency record.');
verified=saved;
for mapName={'Paths','Code'}
    field=mapName{1};
    assert(isequal(sort(fieldnames(saved.(field))), ...
        sort(fieldnames(current.(field)))), ...
        'QC dependency roles changed before path rebinding.');
    roles=fieldnames(saved.(field));
    for i=1:numel(roles)
        key=roles{i};
        prior=saved.(field).(key);
        assert(isstruct(prior) && isfield(prior,'path') && ...
            isfield(prior,'sha256') && isfield(prior,'algorithm'), ...
            'Incomplete verified QC dependency: %s',key);
        newPath=char(string(current.(field).(key)));
        if contains(key,'Inventory')
            % Inventory fields contain literal listings, not file paths.
            assert(strcmp(char(string(prior.path)),newPath), ...
                'QC directory inventory changed: %s',key);
        else
            verified.(field).(key).path=newPath;
        end
    end
end
verified.SamplingRequested=current.SamplingRequested;
end

function local_same_dep(old,current,allowRelocated)
if nargin<3,allowRelocated=false;end
assert(strcmp(char(string(old.MATLABVersion)),char(string(current.MATLABVersion))), ...
    'MATLAB version changed.');
assert(isequaln(old.Demographics,current.Demographics), ...
    'Demographics changed.');
assert(isequal(sort(fieldnames(old.Paths)),sort(fieldnames(current.Paths))) && ...
    isequal(sort(fieldnames(old.Code)),sort(fieldnames(current.Code))), ...
    'QC dependency list changed.');
local_compare_map(old.Paths,current.Paths,allowRelocated);
local_compare_map(old.Code,current.Code,allowRelocated);
end

function local_compare_map(saved,current,allowRelocated)
names=fieldnames(saved);
for k=1:numel(names)
    key=names{k}; item=saved.(key);
    path=char(string(current.(key)));
    assert(isfield(item,'algorithm'), ...
        'Legacy QC fingerprint lacks algorithm: %s',key);
    generated=any(strcmp(key,{'CleanedGroupBOLD', ...
        'CompareGroupBOLD','OriginalGroupBOLD'}));
    assert((generated || (allowRelocated && ~contains(key,'Inventory'))) || ...
        strcmp(char(string(item.path)),path), ...
        'Changed QC input path: %s',key);
    if isempty(path)
        assert(strcmp(char(string(item.sha256)),'<ABSENT>'), ...
            'Changed missing-file contract: %s',key);
    elseif contains(key,'Inventory')
        assert(strcmp(char(string(item.sha256)),'<DIRECTORY_INVENTORY>'), ...
            'Invalid directory inventory contract.');
    else
        assert(isfile(path) && ...
            strcmp(char(string(item.algorithm)),local_algorithm(key,path)) && ...
            strcmpi(local_sha(key,path),char(string(item.sha256))), ...
            'Changed QC dependency content: %s',key);
    end
end
end

function entry=local_file_entry(key,path)
assert(isfile(path),'Missing QC dependency %s: %s',key,path);
entry=struct('path',path,'sha256',local_sha(key,path), ...
    'algorithm',local_algorithm(key,path));
end

function a=local_algorithm(key,path)
% Only newly generated Group BOLD can differ in harmless gzip wrapper
% bytes between runs. Hash the FULL decompressed NIfTI byte stream,
% including header and voxel data, not just numerical summaries.
if any(strcmp(key,{'CleanedGroupBOLD','CompareGroupBOLD', ...
        'OriginalGroupBOLD'})) && endsWith(path,'.nii.gz')
    a='gzip_payload_sha256';
else
    a='file_sha256';
end
end

function h=local_sha(key,path)
if strcmp(local_algorithm(key,path),'gzip_payload_sha256')
    h=cicada_group_gzip_payload_sha256(path);
else
    h=cicada_task_glm_sha256(path);
end
end
