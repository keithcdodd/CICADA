function R = cicada_group_qc_checkpoint_bundle(mode, groupDir, bundleDir)
% CICADA_GROUP_QC_CHECKPOINT_BUNDLE  Lossless per-scan QC MAT partition (v0.2).
% DEVELOPMENT: optional read-only-source export; NO QC-cache reuse authority.
%
% R = cicada_group_qc_checkpoint_bundle('create', groupDir, bundleDir)
% R = cicada_group_qc_checkpoint_bundle('verify', groupDir, bundleDir)
%
% A complete Group QC run saves raw unfiltered QC tables in qc_data.mat
% and qc_corrs_data.mat. CREATE splits these tables into per-scan records
% with original acquisition order, variable-length correlation blocks,
% and source-MAT SHA256 fingerprints.
% VERIFY reassembles the six original tables and compares them to the saved
% MAT files via isequaln. No 4D BOLD is loaded and existing outputs are not
% edited. DO NOT USE these records to skip Group image preparation/QC yet:
% the producer recipe does NOT attest all QC inputs and source dependencies.

assert(nargin==3, 'Provide mode, Group output, and separate bundle output.');
mode = lower(char(string(mode)));
assert(ismember(mode, {'create','verify'}), 'Mode must be create or verify.');
groupDir = char(string(groupDir));
bundleDir = char(string(bundleDir));
assert(isfolder(groupDir), 'Group output directory missing: %s', groupDir);
assert(~local_iswithin(bundleDir, groupDir), ...
    'Bundle output must not be inside the Group source directory.');
paths = {fullfile(groupDir,'qc_data.mat'), fullfile(groupDir,'qc_corrs_data.mat')};
for k=1:2
    assert(isfile(paths{k}), 'Source Group QC MAT missing: %s', paths{k});
end
names = {'group_qc_table','group_compare_qc_table','group_orig_qc_table', ...
    'group_qc_corrs_table','group_compare_qc_corrs_table','group_orig_qc_corrs_table'};
if strcmp(mode,'create')
    assert(~isfolder(bundleDir) && ~isfile(bundleDir), ...
        'Refusing overwrite: checkpoint destination exists: %s', bundleDir);
end
A=load(paths{1}); B=load(paths{2});
S=struct();
for k=1:numel(names)
    name=names{k};
    if k<=3
        assert(isfield(A,name), 'Missing saved QC table: %s',name);
        S.(name)=A.(name);
    else
        assert(isfield(B,name), 'Missing saved correlation table: %s',name);
        S.(name)=B.(name);
    end
    assert(istable(S.(name)), 'Saved QC item is not a table: %s',name);
end
base=S.group_qc_table;
ids=local_ids(base);
n=height(base);
assert(n>0 && numel(unique(ids))==n, 'Empty or duplicated saved Group QC identities.');
% Scalar tables have exactly one row per acquisition. The correlation
% tables have one row PER SAMPLED CORRELATION, often thousands per scan.
% All correlation rows must be grouped by identity and in scalar scan order,
% but the number of rows per scan can differ across all three tables.
counts=zeros(numel(names),n);
for k=1:numel(names)
    T=S.(names{k});
    if k<=3
        if k==1 || height(T)>0
            assert(height(T)==n, 'Scalar QC table row count differs: %s',names{k});
            assert(isequal(local_ids(T),ids), ...
                'Scalar QC table identity/order mismatch: %s',names{k});
            counts(k,:)=ones(1,n);
        else
            % Group orig-only mode may save table() for optional stages.
            assert(height(T)==0, 'Unexpected optional scalar QC rows.');
        end
    elseif height(T)>0
        [found,ind]=ismember(local_ids(T),ids);
        assert(all(found), ...
            'Unknown scan identity in sampled correlation table: %s', names{k});
        assert(all(diff(ind)>=0), ...
            'Sampled correlation scan blocks are out of order: %s', names{k});
        counts(k,:)=accumarray(ind,1,[n 1]).';
    end
end
assert(all(sum(counts,2)==cellfun(@(x)height(S.(x)),names).'), ...
    'Per-scan row totals do not match source tables.');
hashes=string({local_sha256(paths{1}),local_sha256(paths{2})});
manifestName='checkpoint_manifest.mat';
if strcmp(mode,'create')
    % Stage beside final destination, publish only after successful export.
    [parentDir,~,~]=fileparts(bundleDir);
    if isempty(parentDir), parentDir=pwd; end
    assert(isfolder(parentDir), 'Checkpoint parent directory missing: %s',parentDir);
    stagingDir=tempname(parentDir);
    [ok,msg]=mkdir(stagingDir);
    assert(ok, 'Cannot create checkpoint staging directory: %s',msg);
    stagingCleanup=onCleanup(@()local_cleanup(stagingDir)); %#ok<NASGU>
    files=strings(n,1); fileHash=strings(n,1);
    for i=1:n
        % Canonical, safe filename: ID is validated against the table.
        cleanKey=regexprep(char(ids(i)),'[^A-Za-z0-9_-]','_');
        files(i)=string(sprintf('%03d_%s.mat',i,cleanKey));
        dest=fullfile(stagingDir,char(files(i)));
        assert(~isfile(dest), 'Refusing checkpoint overwrite: %s',dest);
        checkpoint=struct();
        checkpoint.Schema='cicada_group_scan_qc_bundle_v02';
        checkpoint.ScanKey=ids(i);
        checkpoint.ProcessedRow=i;
        checkpoint.GroupDir=string(groupDir);
        checkpoint.SourceMAT_SHA256=hashes;
        checkpoint.Tables=struct();
        for k=1:numel(names)
            T=S.(names{k});
            before=sum(counts(k,1:i-1));
            nRows=counts(k,i);
            checkpoint.Tables.(names{k})=T(before+(1:nRows),:);
        end
        save(dest,'checkpoint','-v7.3');
        fileHash(i)=string(local_sha256(dest));
    end
    Manifest=struct('Schema','cicada_group_scan_qc_manifest_v02', ...
        'SourceGroupDir',string(groupDir), ...
        'SourceMATPaths',string(paths), ...
        'SourceMAT_SHA256',hashes, ...
        'TableNames',{names},'ScanKeys',ids,'Files',files, ...
        'FileSHA256',fileHash,'RowCount',n, ...
        'RowsPerScan',counts,'TableRowCounts',sum(counts,2), ...
        'ReuseAuthorized',false, ...
        'Scope', ['Lossless preservation of raw scalar and sampled-correlation ', ...
           'QC tables only; no validation of complete per-scan dependencies.']);
    save(fullfile(stagingDir,manifestName),'Manifest','-v7');
    assert(~isfolder(bundleDir) && ~isfile(bundleDir), ...
        'Checkpoint destination appeared during export; refusing overwrite.');
    [ok,msg]=movefile(stagingDir,bundleDir);
    assert(ok, 'Cannot publish complete checkpoint bundle: %s',msg);
elseif strcmp(mode,'verify')
    p=fullfile(bundleDir,manifestName);
    assert(isfile(p), 'Checkpoint manifest missing: %s',p);
    D=load(p,'Manifest');
    assert(isfield(D,'Manifest'),'Invalid checkpoint manifest.');
    Manifest=D.Manifest;
    assert(strcmp(Manifest.Schema,'cicada_group_scan_qc_manifest_v02'), ...
        'Checkpoint manifest schema mismatch.');
    assert(strcmp(char(Manifest.SourceGroupDir),groupDir), ...
        'Checkpoint source Group path differs.');
    assert(Manifest.RowCount==n && isequal(Manifest.ScanKeys,ids), ...
        'Checkpoint scan count or order differs from current source.');
    assert(isequal(Manifest.TableNames,names) && ...
        isequal(Manifest.RowsPerScan,counts) && ...
        isequal(Manifest.TableRowCounts,sum(counts,2)), ...
        'Checkpoint table schema or per-scan row counts differ.');
    assert(isequal(string(Manifest.SourceMAT_SHA256),hashes), ...
        'Source Group MAT content changed since checkpoint creation.');
    assert(numel(Manifest.Files)==n && numel(unique(Manifest.Files))==n, ...
        'Missing or duplicate checkpoint filenames.');
    reconstructed=struct();
    for k=1:numel(names)
        reconstructed.(names{k})=S.(names{k})([],:);
    end
    for i=1:n
        f=fullfile(bundleDir,char(Manifest.Files(i)));
        assert(isfile(f), 'Missing checkpoint: %s',f);
        assert(strcmpi(local_sha256(f),char(Manifest.FileSHA256(i))), ...
            'Checkpoint file hash mismatch: %s',f);
        D=load(f,'checkpoint');
        assert(isfield(D,'checkpoint'), 'Malformed checkpoint: %s',f);
        c=D.checkpoint;
        assert(strcmp(c.Schema,'cicada_group_scan_qc_bundle_v02') && ...
            isequal(string(c.ScanKey),ids(i)) && c.ProcessedRow==i && ...
            isequal(string(c.SourceMAT_SHA256),hashes), ...
            'Checkpoint identity or provenance differs: %s',f);
        for k=1:numel(names)
            name=names{k};
            assert(isfield(c.Tables,name) && istable(c.Tables.(name)), ...
                'Missing QC checkpoint table %s: %s',name,f);
            T=c.Tables.(name);
            assert(height(T)==counts(k,i), ...
                'Checkpoint row count mismatch for %s scan %d',name,i);
            if height(T)>0
                assert(all(local_ids(T)==ids(i)), ...
                    'Checkpoint table identity mismatch: %s',name);
            end
            reconstructed.(name)=[reconstructed.(name);T]; %#ok<AGROW>
        end
    end
    for k=1:numel(names)
        name=names{k};
        assert(isequaln(reconstructed.(name),S.(name)), ...
            'Reassembled QC table differs from source: %s',name);
    end
end
R=struct('Mode',string(mode),'QCScans',n,'ScanKeys',ids, ...
    'SourceMatSHA256',hashes,'BundleDir',string(bundleDir), ...
    'TableCount',numel(names),'TableRowCounts',sum(counts,2), ...
    'RowsPerScan',counts,'ReuseAuthorized',false);
% The caller prints one user-facing cohort summary. This utility
% performs archive integrity checks silently; the result explicitly
% has ReuseAuthorized=false because a checkpoint alone is not a cache.
end

function ids=local_ids(T)
required={'subject','session','task'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'QC table missing subject/session/task keys.');
sub=regexprep(strtrim(string(T.subject)),'^sub-','');
ses=regexprep(strtrim(string(T.session)),'^ses-','');
task=strtrim(string(T.task));
assert(all(~ismissing(sub) & ~ismissing(ses) & ~ismissing(task) & ...
    strlength(sub)>0 & strlength(ses)>0 & strlength(task)>0), ...
    'Missing Group scan identifier.');
ids="sub-"+sub+"/ses-"+ses+"/"+task;
ids=ids(:);
end

function tf=local_iswithin(candidate, parent)
% Reject same directory and descendants, including lexical .. aliases.
% canonicalize parent and candidate parent via java File (path may not exist)
a=char(javaObject('java.io.File',candidate).getCanonicalPath());
b=char(javaObject('java.io.File',parent).getCanonicalPath());
tf=strcmp(a,b) || startsWith(a,[b filesep]);
end

function h=local_sha256(p)
fid=fopen(p,'rb');
assert(fid>=0,'Cannot read hash input: %s',p);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=javaMethod('getInstance','java.security.MessageDigest','SHA-256');
d=dir(p); remaining=double(d.bytes);
while remaining>0
    k=min(2^20,remaining);
    [bytes,count]=fread(fid,k,'*uint8');
    assert(count==k,'Short read while hashing %s',p);
    md.update(typecast(bytes,'int8'));
    remaining=remaining-count;
end
[errmsg,err]=ferror(fid);
assert(err==0,'Hash read failed: %s %s',p,errmsg);
raw=typecast(int8(md.digest()),'uint8');
h=lower(reshape(dec2hex(raw,2).',1,[]));
end

function local_cleanup(p)
if isfolder(p), rmdir(p,'s'); end
end
