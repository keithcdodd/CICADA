function R = cicada_group_preparation_cache_v01(cfg)
% CICADA_GROUP_PREPARATION_CACHE_V01  Strict opt-in matched BOLD reuse.
% DEVELOPMENT: matched-preparation reuse validated end-to-end on two real resting scans. Per-scan QC reuse remains disabled.
% cfg.SourceGroupDir: completed earlier Group QC output (never overwritten).
% cfg.RecipeConfig: exact cicada_group_producer_recipe_v01 begin configuration
%                   for the new run, including current inputs/code files.
% cfg.WriteOutput: false for read-only eligibility, true for verified copy.
%
% Earlier producer-time receipt must be intact and match original inputs,
% all recorded source code, exact run identity/order, requested processing,
% image geometry and MATLAB version. A new cache receipt records the
% verified copy and its original recipe; it does not impersonate a freshly
% executed temporal transformation. Fail closed on a missing/mismatched
% dependency. No fallback to a potentially stale product is attempted.

assert(nargin==1 && isstruct(cfg) && isscalar(cfg), 'Expected cfg struct.');
assert(all(isfield(cfg, {'SourceGroupDir','RecipeConfig','WriteOutput'})), ...
    'Missing cache configuration fields.');
assert((islogical(cfg.WriteOutput) || isnumeric(cfg.WriteOutput)) && ...
    isscalar(cfg.WriteOutput) && any(double(cfg.WriteOutput)==[0 1]), ...
    'WriteOutput must be scalar 0 or 1.');
source = char(string(cfg.SourceGroupDir));
assert(isfolder(source), 'Cache source Group directory missing.');
C=cfg.RecipeConfig;
assert(isstruct(C)&&isscalar(C)&&all(isfield(C, ...
    {'recipePath','preparationOutputDir','run','inputs','codeFiles','requestedProcessing'})), ...
    'Incomplete current producer recipe config.');
assert(exist('cicada_group_producer_recipe_v01','file')==2 && ...
    exist('cicada_task_glm_sha256','file')==2, ...
    'CICADA producer/hash helpers missing from MATLAB path.');
assert(strcmp(char(string(C.requestedProcessing.EffectiveProcessingPath)), ...
    'matched_temporal_ica'), 'Only matched temporal/ICA preparation can be reused.');
newDir=char(string(C.preparationOutputDir));
newReceipt=char(string(C.recipePath));
assert(isfolder(newDir) && isfolder(fileparts(newReceipt)), ...
    'New Group data/receipt directories must exist.');
assert(~local_inside(newDir,source) && ~local_inside(source,newDir), ...
    'The cache source and destination may not be nested.');
assert(~isfile(newReceipt),'Refusing to overwrite a preparation receipt.');
sub=char(string(C.run.Subject)); ses=char(string(C.run.Session));
task=char(string(C.run.Task));
assert(~isempty(regexp(sub,'^[A-Za-z0-9_-]+$','once')) && ...
    ~isempty(regexp(ses,'^[A-Za-z0-9_-]+$','once')) && ...
    ~isempty(regexp(task,'^[A-Za-z0-9_-]+$','once')), ...
    'Unsafe or missing scan identity.');
name=sprintf('sub-%s_ses-%s_task-%s_matched_recipe.json',sub,ses,task);
oldReceipt=fullfile(source,'preparation_recipes',name);
assert(isfile(oldReceipt),'Matched Group cache recipe not found: %s',oldReceipt);
% 'verify' performs SHA-256 checks of EACH historical input, code file,
% and prepared output. These checks also detect mutations after caching.
J=cicada_group_producer_recipe_v01('verify',oldReceipt);
assert(strcmp(char(string(J.Schema)),'cicada_group_preparation_recipe_v01'), ...
    'Invalid producer recipe schema.');
assert(isfield(J,'MATLABVersion') && strcmp(char(string(J.MATLABVersion)),version), ...
    'MATLAB version differs; refusing preparation reuse.');
assert(isfield(J,'Run') && isfield(J,'Inputs') && ...
    isfield(J,'CodeFiles') && isfield(J,'PreparedBOLD') && ...
    isfield(J,'ActualTemporal') && isfield(J,'RequestedProcessing'), ...
    'Incomplete saved producer recipe.');
% The run index is deliberately part of identity until reordering is
% explicitly supported; this prevents cross-cohort ambiguity.
local_same_struct(J.Run,C.run,'run identity and geometry');
local_same_struct(J.RequestedProcessing,C.requestedProcessing, ...
    'preparation recipe');
local_same_paths(J.Inputs,C.inputs,'producer input');
local_same_paths(J.CodeFiles,C.codeFiles,'producer source');
assert(isfield(J.PreparedBOLD,'GroupPreparedCleanedBOLD'), ...
    'Prepared BOLD absent from producer recipe.');
prior=char(string(J.PreparedBOLD.GroupPreparedCleanedBOLD.path));
assert(strcmp(fileparts(prior),fullfile(source,'data')), ...
    'Producer output is not in the previous Group data directory.');
[~,filename,ext]=fileparts(prior);
dest=fullfile(newDir,[filename ext]);
assert(~isfile(dest) && ~isfolder(dest), ...
    'Refusing overwrite of new Group prepared BOLD.');
R=struct('Eligible',true,'PreparedBOLD',string(dest), ...
    'SourcePreparedBOLD',string(prior), ...
    'SourceRecipe',string(oldReceipt), ...
    'ActualTemporal',J.ActualTemporal, ...
    'ActualSpatial',J.ActualSpatial, ...
    'ReceiptFile',string(newReceipt),'Copied',false, ...
    'QCReuseAuthorized',false);
if ~logical(cfg.WriteOutput)
    fprintf('PREPARATION CACHE ELIGIBLE: %s (no files written)\n',name);
    return
end
% Stage the copy inside the new destination filesystem. Publish only
% after the staged bytes match the producer-attested SHA-256.
originalHash=char(string(J.PreparedBOLD.GroupPreparedCleanedBOLD.sha256));
stageBOLD=tempname(newDir);
stageReceipt='';
publishedBOLD=false;
publishedReceipt=false;
try
    [ok,msg]=copyfile(prior,stageBOLD);
    assert(ok,'Prepared BOLD stage-copy failed: %s',msg);
    stagedHash=cicada_task_glm_sha256(stageBOLD);
    assert(strcmpi(originalHash,stagedHash), ...
        'Prepared BOLD SHA-256 changed during transfer.');
    assert(~isfile(dest),'Prepared BOLD destination appeared during transfer.');
    [ok,msg]=movefile(stageBOLD,dest);
    assert(ok,'Could not publish prepared BOLD: %s',msg);
    publishedBOLD=true;
    copiedHash=cicada_task_glm_sha256(dest);
    assert(strcmpi(originalHash,copiedHash), ...
        'Published prepared BOLD SHA-256 changed.');
    % Recheck all producer files after transfer to catch concurrent edits.
    cicada_group_producer_recipe_v01('verify',oldReceipt);
    % The receipt is new provenance and must NOT bear producer schema.
    receipt=struct('Schema','cicada_group_preparation_cache_copy_v01', ...
        'Assurance','HASH_VERIFIED_COPY_NO_RECOMPUTATION', ...
        'Run',C.run,'RequestedProcessing',C.requestedProcessing, ...
        'ParentRecipe',string(oldReceipt), ...
        'ParentRecipeSHA256',string(cicada_task_glm_sha256(oldReceipt)), ...
        'SourcePreparedBOLD',string(prior), ...
        'DestinationPreparedBOLD',string(dest), ...
        'PreparedBOLD_SHA256',string(copiedHash), ...
        'RecomputedByThisRun',false, ...
        'PerScanQCReused',false);
    stageReceipt=tempname(fileparts(newReceipt));
    fid=fopen(stageReceipt,'w');
    assert(fid>=0,'Could not create cache receipt staging file.');
    n=fprintf(fid,'%s\n',jsonencode(receipt));
    status=fclose(fid);
    assert(n>0 && status==0,'Cache receipt could not be written.');
    assert(~isfile(newReceipt),'Cache receipt destination appeared mid-copy.');
    [ok,msg]=movefile(stageReceipt,newReceipt);
    assert(ok,'Cache receipt publish failed: %s',msg);
    publishedReceipt=true;
    Q=jsondecode(fileread(newReceipt));
    assert(strcmp(char(string(Q.Schema)),receipt.Schema) && ...
        strcmpi(cicada_task_glm_sha256(dest),char(Q.PreparedBOLD_SHA256)), ...
        'Published cache receipt could not be verified.');
catch ME
    if isfile(stageBOLD), delete(stageBOLD); end
    if ~isempty(stageReceipt) && isfile(stageReceipt), delete(stageReceipt); end
    if publishedReceipt && isfile(newReceipt), delete(newReceipt); end
    if publishedBOLD && isfile(dest), delete(dest); end
    rethrow(ME)
end
R.Copied=true;
fprintf('PREPARATION CACHE COPY VERIFIED: %s\n',dest);
fprintf('LIMIT: compare/original preparation and ALL per-scan QC are recomputed.\n');
end

function local_same_struct(old,current,description)
assert(isstruct(old)&&isscalar(old)&&isstruct(current)&&isscalar(current), ...
    'Invalid %s.',description);
a=sort(fieldnames(old)); b=sort(fieldnames(current));
assert(isequal(a,b),'Changed field list in %s.',description);
for j=1:numel(a)
    key=a{j}; x=old.(key); y=current.(key);
    if ischar(x)||isstring(x)||ischar(y)||isstring(y)
        match=isequal(string(x),string(y));
    else
        % JSON decoding may turn a numeric row vector into a column.
        % Accept orientation-only changes for vectors, but preserve
        % ordered values and compare true matrices (e.g., 4x4 affines)
        % without reshaping or transposition.
        if isnumeric(x) || islogical(x)
            assert(isnumeric(y) || islogical(y), ...
                'Changed %s type: %s.',description,key);
        end
        if (isnumeric(x) || islogical(x)) && ...
                (isnumeric(y) || islogical(y)) && ...
                isvector(x) && isvector(y)
            match=isequaln(double(x(:)),double(y(:)));
        else
            match=isequaln(x,y);
        end
    end
    assert(match,'Changed %s: %s.',description,key);
end
end

function local_same_paths(saved,actual,description)
assert(isstruct(saved)&&isscalar(saved)&&isstruct(actual)&&isscalar(actual), ...
    'Invalid %s file map.',description);
a=sort(fieldnames(saved)); b=sort(fieldnames(actual));
assert(isequal(a,b),'Changed %s file list.',description);
for j=1:numel(a)
    key=a{j};
    assert(isfield(saved.(key),'path') && ...
        strcmp(char(string(saved.(key).path)),char(string(actual.(key)))), ...
        'Changed %s file path: %s.',description,key);
end
end

function yes=local_inside(candidate,parent)
% Character-boundary-safe path containment (no symlink canonicalization).
candidate=char(string(candidate)); parent=char(string(parent));
while numel(parent)>1 && parent(end)==filesep, parent(end)=[]; end
yes=strcmp(candidate,parent) || ...
    startsWith(candidate,[parent filesep]);
end
