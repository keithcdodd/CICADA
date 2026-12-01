function R = cicada_group_reference_cache_v01(action, cfg)
% CICADA_GROUP_REFERENCE_CACHE_V01  Optional, content-verified prepared reference cache.
% Intended ONLY for original and comparison 4D Group-prepared BOLD.
% This does NOT cache per-scan QC or independently reuse its correlated samples.
%
% cfg: CacheDir, ScanKey, Kind ('original'|'comparison'), SourceBOLD,
%      FunctionalMask, SmoothingFWHMmm, FpassHz, DetrendDegree,
%      VoxelwiseScaleFlag, DestinationDir, plus PreparedBOLD for 'save'.
%
% 'lookup': copy a fully verified cache image to a fresh Group data dir.
% 'save': non-destructively archive a newly computed image; never overwrite.
% 'recipe': calculate fingerprints without copying or modifying anything.
%
% No absolute mount/root path is used as a cache-compatibility key.
% Content hashes, scan identity, exact parameters, MATLAB version and code
% fingerprints control eligibility. Original paths remain in the receipt.

assert(isstruct(cfg) && isscalar(cfg),'Expected scalar cache config.');
action=char(string(action));
assert(ismember(action,{'lookup','save','recipe'}),'Unknown reference-cache action.');
required={'CacheDir','ScanKey','Kind','SourceBOLD','FunctionalMask', ...
    'SmoothingFWHMmm','FpassHz','DetrendDegree','VoxelwiseScaleFlag', ...
    'DestinationDir'};
assert(all(isfield(cfg,required)),'Missing reference-cache input.');
root=char(string(cfg.CacheDir));
key=char(string(cfg.ScanKey));
kind=char(string(cfg.Kind));
source=char(string(cfg.SourceBOLD));
mask=char(string(cfg.FunctionalMask));
destDir=char(string(cfg.DestinationDir));
assert(~isempty(root) && ~isempty(destDir) && ...
    ~isempty(regexp(key,'^sub-[A-Za-z0-9_-]+_ses-[A-Za-z0-9_-]+_task-[A-Za-z0-9_-]+$','once')) && ...
    any(strcmp(kind,{'original','comparison'})), ...
    'Invalid cache root, scan key, or reference role.');
assert(isfile(source) && isfile(mask),'Missing source BOLD or functional mask.');
assert(endsWith(source,'.nii.gz') && endsWith(mask,'.nii.gz'), ...
    'Reference cache v01 requires compressed NIfTI inputs.');
assert(isnumeric(cfg.SmoothingFWHMmm) && isscalar(cfg.SmoothingFWHMmm) && ...
    isfinite(cfg.SmoothingFWHMmm) && cfg.SmoothingFWHMmm>=0, ...
    'Invalid smoothing FWHM.');
assert(isnumeric(cfg.DetrendDegree) && isscalar(cfg.DetrendDegree) && ...
    isfinite(cfg.DetrendDegree), 'Invalid detrending degree.');
assert(isnumeric(cfg.FpassHz) && (isempty(cfg.FpassHz) || ...
    (numel(cfg.FpassHz)==2 && all(isfinite(cfg.FpassHz)))), ...
    'Invalid frequency bounds.');
assert(isscalar(cfg.VoxelwiseScaleFlag) && ...
    any(double(cfg.VoxelwiseScaleFlag)==[0 1]), ...
    'Invalid mean100 normalization flag.');
assert(isfolder(destDir),'Destination Group data directory missing.');
assert(exist('cicada_task_glm_sha256','file')==2 && ...
    exist('cicada_group_gzip_payload_sha256','file')==2, ...
    'Missing CICADA hashing helpers.');

% BOLD/mask fingerprints cover decompressed NIfTI header + voxel bytes.
% This preserves a stable key across harmless gzip wrapper differences.
codeNames={'detrend_filter_smooth','cicada_temporal_transform', ...
    'cicada_spatial_smooth_write','cicada_fwhm_mm_to_sigma_vox'};
if logical(cfg.VoxelwiseScaleFlag)
    codeNames=[codeNames,{'voxelwise_scale','call_fsl'}];
end
code=struct();
for j=1:numel(codeNames)
    fn=which(codeNames{j});
    assert(~isempty(fn) && isfile(fn), ...
        'Required reference-preparation code missing: %s',codeNames{j});
    code.(codeNames{j})=cicada_task_glm_sha256(fn);
end
if logical(cfg.VoxelwiseScaleFlag)
    fm=fullfile(getenv('FSLDIR'),'bin','fslmaths');
    assert(isfile(fm), ...
        'Caching voxelwise scaling requires identifiable FSL fslmaths.');
    code.FSLMathsExecutable=cicada_task_glm_sha256(fm);
end
recipe=struct( ...
    'Schema','cicada_group_reference_preparation_v01', ...
    'ScanKey',key,'Kind',kind, ...
    'SourceNiftiPayloadSHA256',cicada_group_gzip_payload_sha256(source), ...
    'MaskNiftiPayloadSHA256',cicada_group_gzip_payload_sha256(mask), ...
    'SmoothingFWHMmm',double(cfg.SmoothingFWHMmm), ...
    'FpassHz',double(reshape(cfg.FpassHz,1,[])), ...
    'DetrendDegree',double(cfg.DetrendDegree), ...
    'VoxelwiseScaleFlag',logical(cfg.VoxelwiseScaleFlag), ...
    'MATLABVersion',version,'CodeSHA256',code, ...
    'FSLOutputType',local_fsl_type(cfg.VoxelwiseScaleFlag));
% Stable field order and UTF-8 encoding, independent of path spelling.
sha=local_text_sha(jsonencode(recipe));
entryDir=fullfile(root,key,kind);
entryNifti=fullfile(entryDir,[sha '.nii.gz']);
entryReceipt=fullfile(entryDir,[sha '.json']);
R=struct('Hit',false,'Saved',false,'Reason','', ...
    'PreparedBOLD',"",'CacheBOLD',string(entryNifti), ...
    'Receipt',string(entryReceipt),'RecipeSHA256',string(sha), ...
    'ContentSHA256',"",'CacheRole',string(kind));
if strcmp(action,'recipe')
    R.Reason='fingerprinted';
    return
end
if strcmp(action,'lookup')
    try
        assert(isfile(entryReceipt) && isfile(entryNifti), ...
            'No matching cached reference image and receipt.');
        old=jsondecode(fileread(entryReceipt));
        assert(isfield(old,'Recipe') && isfield(old,'PreparedPayloadSHA256') && ...
            isfield(old,'PreparedBasename') && isfield(old,'RecipeSHA256'), ...
            'Incomplete reference cache receipt.');
        assert(strcmp(old.RecipeSHA256,sha) && ...
            strcmp(local_text_sha(jsonencode(old.Recipe)),sha), ...
            'Cache receipt recipe mismatch.');
        expected=char(string(old.PreparedPayloadSHA256));
        assert(strcmpi(cicada_group_gzip_payload_sha256(entryNifti),expected), ...
            'Cached reference image content mismatch.');
        base=char(string(old.PreparedBasename));
        assert(strcmp(base,local_basename(base)) && endsWith(base,'.nii.gz'), ...
            'Unsafe cached output basename.');
        output=fullfile(destDir,base);
        assert(~isfile(output) && ~isfolder(output), ...
            'Destination reference image already exists.');
        % Copy to a temporary name and publish only after integrity check.
        stage=[tempname(destDir) '.nii.gz'];
        try
            [ok,msg]=copyfile(entryNifti,stage);
            assert(ok,'Reference cache stage-copy failed: %s',msg);
            assert(strcmpi(cicada_group_gzip_payload_sha256(stage),expected), ...
                'Reference cache stage-copy content mismatch.');
            assert(~isfile(output),'Destination appeared during copy.');
            [ok,msg]=movefile(stage,output);
            assert(ok,'Reference cache publish failed: %s',msg);
        catch err
            if isfile(stage),delete(stage);end
            rethrow(err)
        end
        R.Hit=true;
        R.PreparedBOLD=string(output);
        R.ContentSHA256=string(expected);
        R.Reason='verified reuse';
    catch ME
        R.Reason=char(string(ME.identifier)+": "+string(ME.message));
    end
    return
end

assert(isfield(cfg,'PreparedBOLD'),'Save requires PreparedBOLD.');
prepared=char(string(cfg.PreparedBOLD));
assert(isfile(prepared) && startsWith(prepared,[destDir filesep]), ...
    'Prepared reference image must exist inside current Group data directory.');
assert(endsWith(prepared,'.nii.gz'),'Expected a compressed prepared NIfTI.');
% Cache is OPTIONAL. Malformed/occupied entry must never silently replace data.
if isfile(entryReceipt) || isfile(entryNifti)
    R.Reason='cache entry already exists; no overwrite performed';
    return
end
if ~isfolder(entryDir)
    [ok,msg]=mkdir(entryDir);
    assert(ok,'Cannot create reference cache directory: %s',msg);
end
h=cicada_group_gzip_payload_sha256(prepared);
receipt=struct('Schema','cicada_group_reference_cache_receipt_v01', ...
    'RecipeSHA256',sha,'Recipe',recipe, ...
    'SourcePathAtCreation',source,'MaskPathAtCreation',mask, ...
    'PreparedPathAtCreation',prepared, ...
    'PreparedBasename',local_basename(prepared), ...
    'PreparedPayloadSHA256',h, ...
    'SavedLocal',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'));
stageNifti=[tempname(entryDir) '.nii.gz'];
stageReceipt=[tempname(entryDir) '.json'];
publishedNifti=false;
try
    [ok,msg]=copyfile(prepared,stageNifti);
    assert(ok,'Cannot stage reference cache image: %s',msg);
    assert(strcmpi(cicada_group_gzip_payload_sha256(stageNifti),h), ...
        'Reference cache staging altered data.');
    local_json(stageReceipt,receipt);
    assert(~isfile(entryNifti) && ~isfile(entryReceipt), ...
        'Reference cache entry appeared during staging.');
    [ok,msg]=movefile(stageNifti,entryNifti);
    assert(ok,'Cannot publish reference cache image: %s',msg);
    publishedNifti=true;
    [ok,msg]=movefile(stageReceipt,entryReceipt);
    assert(ok,'Cannot publish reference cache receipt: %s',msg);
    assert(strcmpi(cicada_group_gzip_payload_sha256(entryNifti),h), ...
        'Reference cache publication altered data.');
catch ME
    if isfile(stageNifti),delete(stageNifti);end
    if isfile(stageReceipt),delete(stageReceipt);end
    if publishedNifti && isfile(entryNifti) && ~isfile(entryReceipt)
        delete(entryNifti);
    end
    rethrow(ME)
end
R.Saved=true;
R.Reason='new verified reference cache entry';
R.ContentSHA256=string(h);
end

function h=local_text_sha(s)
bytes=unicode2native(char(s),'UTF-8');
d=java.security.MessageDigest.getInstance('SHA-256');
d.update(uint8(bytes));
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end

function b=local_basename(p)
[~,name,ext]=fileparts(p);
b=[name ext];
end

function local_json(path,s)
fid=fopen(path,'w');
assert(fid>=0,'Cannot create reference cache receipt: %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
n=fprintf(fid,'%s\n',jsonencode(s));
assert(n>0,'Cannot write reference cache receipt.');
end

function t=local_fsl_type(flag)
if logical(flag)
    t=getenv('FSLOUTPUTTYPE');
else
    t='not_used';
end
end
