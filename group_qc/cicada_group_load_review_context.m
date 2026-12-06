function [C,source,h] = cicada_group_load_review_context(matFile,verifyContent)
% Read compact review evidence; retain one content-keyed in-memory cache.
% New producers save the compact variable inside the authoritative MAT.
% Older results are projected once per unchanged MAT per MATLAB session.
% Default: verify actual bytes, including on cache hits. For read-only UI
% use verifyContent=false to reuse a previously verified context when file
% size and modification time are unchanged. Such hits are not verification;
% all staged/approval boundaries must request fresh content verification.
% The returned h identifies the cached context, NOT necessarily current
% bytes on a metadata-only hit. No disk writes or caller-provided cache.
if nargin<2, verifyContent=true; end
assert(islogical(verifyContent) && isscalar(verifyContent));
persistent cachedPath cachedHash cachedContext cachedStamp
matFile=char(java.io.File(char(string(matFile))).getCanonicalPath());
assert(isfile(matFile),'Group QC results missing: %s',matFile);
stamp=local_stamp(matFile);
if ~verifyContent && ~isempty(cachedHash) && strcmp(matFile,cachedPath) && ...
        stamp(2)>0 && isequal(stamp,cachedStamp)
    C=cachedContext; h=cachedHash; source="memory_unverified"; return
end
h=local_sha(matFile);
if ~isempty(cachedHash) && strcmp(matFile,cachedPath) && strcmp(h,cachedHash)
    assert(isequal(stamp,local_stamp(matFile)), ...
        'Group QC changed during verification; retry.');
    cachedStamp=stamp; C=cachedContext; source="memory"; return
end
vars=whos('-file',matFile);
if any(strcmp({vars.name},'Group_Review_Context'))
    S=load(matFile,'Group_Review_Context');
    C=S.Group_Review_Context;
    assert(isstruct(C) && isscalar(C) && isfield(C,'SchemaVersion') && ...
        isequal(C.SchemaVersion,1) && isfield(C,'final_qc_table') && ...
        istable(C.final_qc_table),'Invalid compact Group review context.');
    source="compact";
else
    S=load(matFile,'Group_QC');
    assert(isfield(S,'Group_QC'),'Saved MAT lacks Group_QC.');
    C=cicada_group_make_review_context(S.Group_QC);
    source="legacy";
end
assert(strcmp(h,local_sha(matFile)), ...
    'Group QC changed while reading review context; retry after producer finishes.');
assert(isequal(stamp,local_stamp(matFile)), ...
    'Group QC changed while reading review context; retry.');
cachedPath=matFile; cachedHash=h; cachedContext=C; cachedStamp=stamp;
end

function stamp=local_stamp(path)
f=java.io.File(path);
assert(f.isFile(),'Group QC results missing: %s',path);
stamp=[double(f.length()),double(f.lastModified())];
end

function h=local_sha(path)
% Use bounded blocks and reject partial reads rather than caching them.
fid=fopen(path,'rb'); assert(fid>=0,'Cannot read %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
a=dir(path); assert(isscalar(a),'Cannot inspect %s',path);
remaining=double(a.bytes);
while remaining>0
    count=min(1048576,remaining);
    [b,n]=fread(fid,count,'*uint8');
    assert(n==count,'Short read while hashing %s',path);
    d.update(typecast(b,'int8'));
    remaining=remaining-n;
end
[msg,err]=ferror(fid); assert(err==0,'Hash read failed: %s',msg);
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end
