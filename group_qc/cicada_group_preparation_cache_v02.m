function R = cicada_group_preparation_cache_v02(cfg)
% CICADA_GROUP_PREPARATION_CACHE_V02  Verified, order-independent reuse.
% cfg.SourceGroupDir, cfg.RecipeConfig, cfg.WriteOutput.
% Eligibility errors are PER-SCAN MISSES. Unsafe destination/configuration
% and write failures remain fatal; no fallback after a partial publication.
% Supports original v01 producer recipes and chained v01/v02 copy receipts.
% Each v02 receipt records its immutable parent and origin hashes.
assert(nargin==1 && isstruct(cfg) && isscalar(cfg), 'Expected scalar cfg.');
assert(all(isfield(cfg,{'SourceGroupDir','RecipeConfig','WriteOutput'})), ...
    'Missing preparation cache configuration.');
assert(isscalar(cfg.WriteOutput) && ...
    (islogical(cfg.WriteOutput) || isnumeric(cfg.WriteOutput)) && ...
    isfinite(double(cfg.WriteOutput)) && any(double(cfg.WriteOutput)==[0 1]), ...
    'WriteOutput must be 0/1.');
C=cfg.RecipeConfig;
assert(isstruct(C) && isscalar(C) && ...
    all(isfield(C,{'recipePath','preparationOutputDir','run','inputs', ...
                    'codeFiles','requestedProcessing'})), 'Incomplete producer config.');
assert(strcmp(char(string(C.requestedProcessing.EffectiveProcessingPath)), ...
    'matched_temporal_ica'),'Only matched temporal/ICA can be reused.');
assert(exist('cicada_group_producer_recipe_v01','file')==2 && ...
    exist('cicada_task_glm_sha256','file')==2,'Missing provenance/hash helpers.');
source=char(string(cfg.SourceGroupDir));
newDir=char(string(C.preparationOutputDir));
newReceipt=char(string(C.recipePath));
assert(isfolder(newDir) && isfolder(fileparts(newReceipt)), ...
    'Destination data and recipe directories must already exist.');
assert(~isfile(newReceipt) && ~isfolder(newReceipt), ...
    'Refusing preparation receipt overwrite.');
assert(isfolder(source),'Cache source Group directory missing.');
assert(~local_inside(newDir,source) && ~local_inside(source,newDir), ...
    'Cache source and destination must not nest.');
run=C.run;
sub=char(string(run.Subject)); ses=char(string(run.Session));
task=char(string(run.Task));
assert(~isempty(regexp(sub,'^[A-Za-z0-9_-]+$','once')) && ...
       ~isempty(regexp(ses,'^[A-Za-z0-9_-]+$','once')) && ...
       ~isempty(regexp(task,'^[A-Za-z0-9_-]+$','once')), ...
       'Invalid scan identity.');
name=sprintf('sub-%s_ses-%s_task-%s_matched_recipe.json',sub,ses,task);
assert(strcmp(newReceipt,fullfile(fileparts(newReceipt),name)), ...
    'Unexpected preparation receipt name.');
oldReceipt=fullfile(source,'preparation_recipes',name);
R=struct('Eligible',false,'Reason','','Copied',false, ...
    'PreparedBOLD',"",'SourcePreparedBOLD',"", ...
    'ProducerRecipeFile',"",'ReceiptFile',"", ...
    'ActualTemporal',struct(),'ActualSpatial',struct(), ...
    'CopyDepth',0,'QCReuseAuthorized',false);
try
    [prior,oldHash,root,origin,depth] = local_verify_chain(oldReceipt,{},0);
    local_same_run(root.Run,run);
    local_same_value(root.RequestedProcessing,C.requestedProcessing, ...
        'matched processing parameters');
    local_same_files(root.Inputs,C.inputs,'input');
    local_same_files(root.CodeFiles,C.codeFiles,'producer code');
    assert(strcmp(char(string(root.MATLABVersion)),version), ...
        'MATLAB version changed.');
    assert(strcmp(fileparts(prior),fullfile(source,'data')), ...
        'Source prepared image is outside source Group data directory.');
    [~,fname,ext]=fileparts(prior);
    dest=fullfile(newDir,[fname ext]);
    assert(~isfile(dest) && ~isfolder(dest), ...
        'Prepared image destination already exists.');
catch ME
    R.Reason=char(string(ME.identifier) + ": " + string(ME.message));
    return
end
R.Eligible=true;
R.Reason='verified';
R.PreparedBOLD=string(dest);
R.SourcePreparedBOLD=string(prior);
R.ProducerRecipeFile=string(origin);
R.ReceiptFile=string(newReceipt);
R.ActualTemporal=root.ActualTemporal;
R.ActualSpatial=root.ActualSpatial;
R.CopyDepth=depth+1;
if ~logical(cfg.WriteOutput)
    return
end
stageBOLD=tempname(newDir); stageReceipt=tempname(fileparts(newReceipt));
publishedBOLD=false; publishedReceipt=false;
try
    [ok,msg]=copyfile(prior,stageBOLD);
    assert(ok,'Preparation stage-copy failed: %s',msg);
    assert(strcmpi(cicada_task_glm_sha256(stageBOLD),oldHash), ...
        'Staged prepared BOLD hash mismatch.');
    assert(~isfile(dest),'Prepared output destination appeared.');
    [ok,msg]=movefile(stageBOLD,dest);
    assert(ok,'Failed to publish prepared image: %s',msg);
    publishedBOLD=true;
    assert(strcmpi(cicada_task_glm_sha256(dest),oldHash), ...
        'Published prepared BOLD hash mismatch.');
    % Recheck complete chain following transfer, catching concurrent edits.
    [~,rechecked]=local_verify_chain(oldReceipt,{},0);
    assert(strcmpi(rechecked,oldHash),'Source changed during copy.');
    receipt=struct('Schema','cicada_group_preparation_cache_copy_v02', ...
        'Assurance','HASH_VERIFIED_COPY_NO_RECOMPUTATION', ...
        'Run',run,'RequestedProcessing',C.requestedProcessing, ...
        'ParentRecipe',oldReceipt, ...
        'ParentRecipeSHA256',cicada_task_glm_sha256(oldReceipt), ...
        'OriginProducerRecipe',origin, ...
        'OriginProducerRecipeSHA256',cicada_task_glm_sha256(origin), ...
        'SourcePreparedBOLD',prior, ...
        'DestinationPreparedBOLD',dest, ...
        'PreparedBOLD_SHA256',oldHash, ...
        'CopyDepth',depth+1, 'MATLABVersion',version, ...
        'RecomputedByThisRun',false,'PerScanQCReused',false);
    fid=fopen(stageReceipt,'w');
    assert(fid>=0,'Failed to open preparation receipt staging file.');
    count=fprintf(fid,'%s\n',jsonencode(receipt));
    closeStatus=fclose(fid);
    assert(count>0 && closeStatus==0,'Failed to write preparation receipt.');
    assert(~isfile(newReceipt),'Preparation receipt destination appeared.');
    [ok,msg]=movefile(stageReceipt,newReceipt);
    assert(ok,'Failed to publish preparation receipt: %s',msg);
    publishedReceipt=true;
    [confirmed,confirmedHash,~,~,confirmedDepth]= ...
        local_verify_chain(newReceipt,{},0);
    assert(strcmp(confirmed,dest) && strcmpi(confirmedHash,oldHash) && ...
        confirmedDepth==depth+1,'Published preparation lineage invalid.');
catch ME
    if isfile(stageBOLD), delete(stageBOLD); end
    if isfile(stageReceipt), delete(stageReceipt); end
    if publishedReceipt && isfile(newReceipt), delete(newReceipt); end
    if publishedBOLD && isfile(dest), delete(dest); end
    rethrow(ME)
end
R.Copied=true;
end

function [boldPath,boldHash,root,origin,depth]=local_verify_chain(p,visited,depth)
assert(depth<=100,'Preparation copy chain exceeds safety limit.');
p=char(string(p));
assert(~any(strcmp(visited,p)),'Cycle detected in preparation copy chain.');
assert(isfile(p),'Missing preparation receipt: %s',p);
J=jsondecode(fileread(p));
assert(isfield(J,'Schema'),'Unknown preparation receipt.');
if strcmp(J.Schema,'cicada_group_preparation_recipe_v01')
    root=cicada_group_producer_recipe_v01('verify',p);
    assert(isfield(root,'Run') && isfield(root,'CodeFiles') && ...
        isfield(root,'ActualTemporal') && isfield(root,'ActualSpatial') && ...
        isfield(root,'PreparedBOLD'),'Incomplete original producer recipe.');
    origin=p;
    boldPath=char(string(root.PreparedBOLD.GroupPreparedCleanedBOLD.path));
    boldHash=char(string(root.PreparedBOLD.GroupPreparedCleanedBOLD.sha256));
    depth=0;
    return
end
assert(any(strcmp(J.Schema,{'cicada_group_preparation_cache_copy_v01', ...
       'cicada_group_preparation_cache_copy_v02'})), ...
       'Unsupported preparation copy receipt schema.');
assert(isfield(J,'ParentRecipe') && isfield(J,'ParentRecipeSHA256') && ...
       isfield(J,'SourcePreparedBOLD') && ...
       isfield(J,'DestinationPreparedBOLD') && ...
       isfield(J,'PreparedBOLD_SHA256'),'Incomplete preparation copy receipt.');
parent=char(string(J.ParentRecipe));
assert(isfile(parent) && ...
       strcmpi(cicada_task_glm_sha256(parent), ...
       char(string(J.ParentRecipeSHA256))), ...
       'Preparation parent receipt hash mismatch.');
[parentBOLD,parentHash,root,origin,parentDepth]= ...
    local_verify_chain(parent,[visited,{p}],depth+1);
assert(strcmp(parentBOLD,char(string(J.SourcePreparedBOLD))), ...
    'Preparation parent output differs.');
assert(strcmpi(parentHash,char(string(J.PreparedBOLD_SHA256))), ...
    'Preparation parent BOLD checksum differs.');
assert(isfield(J,'Run') && isfield(J,'RequestedProcessing'), ...
    'Incomplete preparation copy run/recipe.');
local_same_run(J.Run,root.Run);
local_same_value(J.RequestedProcessing,root.RequestedProcessing, ...
    'copied processing parameters');
if strcmp(J.Schema,'cicada_group_preparation_cache_copy_v02')
    assert(strcmp(char(string(J.OriginProducerRecipe)),origin) && ...
        strcmpi(char(string(J.OriginProducerRecipeSHA256)), ...
        cicada_task_glm_sha256(origin)), 'Producer origin mismatch.');
    assert(J.CopyDepth==parentDepth+1,'Broken preparation copy depth.');
end
boldPath=char(string(J.DestinationPreparedBOLD));
boldHash=char(string(J.PreparedBOLD_SHA256));
assert(isfile(boldPath) && ...
    strcmpi(cicada_task_glm_sha256(boldPath),boldHash), ...
    'Copied prepared BOLD content does not match receipt.');
depth=parentDepth+1;
end

function local_same_run(a,b)
assert(isstruct(a) && isstruct(b) && isscalar(a) && isscalar(b), ...
    'Invalid preparation run identity.');
a=rmfield_if_exists(a,'ProcessedRunIndex');
b=rmfield_if_exists(b,'ProcessedRunIndex');
local_same_value(a,b,'scan identity/geometry');
end

function s=rmfield_if_exists(s,k)
if isfield(s,k), s=rmfield(s,k); end
end

function local_same_value(a,b,what)
if isstruct(a) && isstruct(b)
    assert(isequal(sort(fieldnames(a)),sort(fieldnames(b))), ...
        'Changed %s field list.',what);
    names=fieldnames(a);
    for k=1:numel(names)
        local_same_value(a.(names{k}),b.(names{k}),what);
    end
elseif (isnumeric(a)||islogical(a)) && (isnumeric(b)||islogical(b))
    if isvector(a) && isvector(b)
        assert(isequaln(double(a(:)),double(b(:))),'Changed %s.',what);
    else
        assert(isequaln(double(a),double(b)),'Changed %s.',what);
    end
elseif ischar(a)||isstring(a)||ischar(b)||isstring(b)
    assert(isequal(string(a),string(b)),'Changed %s.',what);
else
    assert(isequaln(a,b),'Changed %s.',what);
end
end

function local_same_files(saved,current,what)
assert(isequal(sort(fieldnames(saved)),sort(fieldnames(current))), ...
    'Changed %s dependency list.',what);
names=fieldnames(saved);
for k=1:numel(names)
    key=names{k};
    assert(strcmp(char(string(saved.(key).path)),char(string(current.(key)))), ...
        'Changed %s file path: %s.',what,key);
    assert(isfile(char(string(current.(key)))),'Missing %s file: %s.',what,key);
    assert(strcmpi(cicada_task_glm_sha256(char(string(current.(key)))), ...
        char(string(saved.(key).sha256))), ...
        'Changed %s content: %s.',what,key);
end
end

function tf=local_inside(candidate,parent)
% Canonicalize lexical .. and symlink aliases via Java before comparison.
a=char(javaObject('java.io.File',candidate).getCanonicalPath());
b=char(javaObject('java.io.File',parent).getCanonicalPath());
tf=strcmp(a,b) || startsWith(a,[b filesep]);
end
