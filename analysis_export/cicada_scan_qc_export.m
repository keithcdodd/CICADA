function result = cicada_scan_qc_export(cfg)
% CICADA_SCAN_QC_EXPORT Read-only, MATLAB-only acquisition/QC export prototype.
%
%   result = cicada_scan_qc_export(cfg)
%
% Required:
%   cfg.cicada_root      CICADA subject derivatives root (contains sub-*).
%
% Optional:
%   cfg.output_dir       New/empty folder OUTSIDE the CICADA source root.
%   cfg.fd_thresholds    Descriptive FD thresholds in mm (default [0.2 0.5]).
%   cfg.dry_run          Default true; set false to explicitly write TSVs.
%
% Reads only CICADA output files; does NOT require Python, fMRIPrep output,
% or FSL execution. The exporter does not decide Manual/Auto selection,
% Group inclusion, censoring, or statistical eligibility.
%
% DEVELOPMENT MODULE: synthetic and real-data MATLAB tests passed; broader validation remains ongoing.
% Review on a small copied fixture before adding it to the CICADA repo.

if nargin ~= 1 || ~isstruct(cfg) || ~isfield(cfg, 'cicada_root')
    error('CICADA:Export:Config', 'Provide struct cfg with cicada_root.');
end
root = char(cfg.cicada_root);
if ~isfolder(root)
    error('CICADA:Export:Root', 'CICADA root does not exist: %s', root);
end
root = canonicalPath(root);
thresholds = [0.2 0.5];
if isfield(cfg, 'fd_thresholds')
    thresholds = double(cfg.fd_thresholds(:)');
end
if isempty(thresholds) || any(~isfinite(thresholds)) || ...
        any(thresholds < 0) || numel(unique(thresholds)) ~= numel(thresholds)
    error('CICADA:Export:Threshold', ...
        'FD thresholds must be unique, finite, nonnegative numbers.');
end
dryRun = true;
if isfield(cfg, 'dry_run')
    dryRun = logical(cfg.dry_run);
    if ~isscalar(dryRun)
        error('CICADA:Export:Config', 'dry_run must be scalar.');
    end
end
outdir = '';
if isfield(cfg, 'output_dir') && ~isempty(cfg.output_dir)
    outdir = char(cfg.output_dir);
    outdir = canonicalPath(outdir);
    rootPrefix = [root filesep];
    if strcmp(outdir, root) || startsWith(outdir, rootPrefix)
        error('CICADA:Export:Safety', ...
            'Output directory must be outside the CICADA source tree.');
    end
end
if ~dryRun && isempty(outdir)
    error('CICADA:Export:Config', 'output_dir is required to write results.');
end
if ~dryRun && isfolder(outdir) && ~isempty(dirNonDots(outdir))
    error('CICADA:Export:Safety', 'Refusing nonempty output directory: %s', outdir);
end

bidsKeys = {'sub','ses','task','run','acq','rec','echo','space','res','dir'};
scanColumns = [{'scan_key','scan_dir'}, bidsKeys, ...
    {'auto_sidecar_present','manual_sidecar_present', ...
    'reviewed_or_selected_stage','cleaned_image_present', ...
    'confounds_present','processing_status','warnings'}];
sourceColumns = {'scan_key','stage','provenance_json','cleaned_bold', ...
    'cleaned_bold_exists','schema_version','producer_stage','git_commit', ...
    'git_branch','git_dirty','generated_at_local','tr_seconds', ...
    'selection_method','signal_ic_n','noise_ic_n', ...
    'denoising_tool','denoising_mode','sidecar_sha256'};
qcColumns = {'scan_key','confounds_file','confounds_sha256', ...
    'n_volumes','n_confounds_columns','fd_valid_n','fd_mean_mm', ...
    'fd_median_mm','fd_max_mm','dvars_valid_n','dvars_mean', ...
    'dvars_median','dvars_max','std_dvars_mean','rmsd_mean', ...
    'motion_outlier_column_n','motion_outlier_flagged_volume_n', ...
    'nonsteady_column_n','nonsteady_flagged_volume_n', ...
    'censoring_applied','warnings'};
for t = 1:numel(thresholds)
    suffix = strrep(num2str(thresholds(t), '%.10g'), '.', 'p');
    qcColumns = [qcColumns, {['fd_gt_' suffix 'mm_n'], ...
        ['fd_gt_' suffix 'mm_fraction_all_volumes']}]; %#ok<AGROW>
end
scanRows = cell(0, numel(scanColumns));
sourceRows = cell(0, numel(sourceColumns));
qcRows = cell(0, numel(qcColumns));

folders = discoverScans(root);
for i = 1:numel(folders)
    scanDir = folders{i};
    scanKey = relativePath(scanDir, root);
    cleaned = fullfile(scanDir, 'cleaned');
    candidates = dir(fullfile(cleaned, '*_CICADA_*_bold.json'));
    stages = {};
    stems = {};
    anyBold = false;
    warnings = {};
    for j = 1:numel(candidates)
        sidecar = fullfile(cleaned, candidates(j).name);
        tokens = regexp(candidates(j).name, ...
            '^(.*)_CICADA_(auto|manual)_nonagg_bold\.json$', 'tokens', 'once');
        if isempty(tokens)
            continue
        end
        stems{end+1} = tokens{1}; %#ok<AGROW>
        stage = tokens{2};
        stages{end+1} = stage; %#ok<AGROW>
        bold = regexprep(sidecar, '\.json$', '.nii.gz');
        hasBold = isfile(bold);
        anyBold = anyBold || hasBold;
        try
            p = jsondecode(fileread(sidecar));
            srow = {scanKey, stage, relativePath(sidecar, root), ...
                relativePath(bold, root), hasBold, ...
                nested(p, {'ProvenanceSchemaVersion'}, ''), ...
                nested(p, {'Pipeline','Stage'}, ''), ...
                nested(p, {'Pipeline','Git','Commit'}, ''), ...
                nested(p, {'Pipeline','Git','Branch'}, ''), ...
                nested(p, {'Pipeline','Git','Dirty'}, ''), ...
                nested(p, {'GeneratedAtLocal'}, ''), ...
                nested(p, {'RepetitionTime'}, NaN), ...
                nested(p, {'ICSelection','Method'}, ''), ...
                nIDs(p, 'SignalICs'), nIDs(p, 'NoiseICs'), ...
                nested(p, {'Denoising','Tool'}, ''), ...
                nested(p, {'Denoising','Mode'}, ''), sha256File(sidecar)};
            sourceRows(end+1,:) = srow; %#ok<AGROW>
        catch ME
            warnings{end+1} = ['invalid_sidecar_' stage '_' ME.identifier]; %#ok<AGROW>
        end
        if ~hasBold
            warnings{end+1} = ['missing_cleaned_image_' stage]; %#ok<AGROW>
        end
    end
    if numel(unique(stages)) < numel(stages)
        warnings{end+1} = 'duplicate_stage_sidecars'; %#ok<AGROW>
    end
    if numel(unique(stems)) > 1
        warnings{end+1} = 'conflicting_acquisition_stems'; %#ok<AGROW>
    end
    stem = '';
    if ~isempty(stems)
        stem = stems{1};
    end
    ids = bidsIdentity(stem, scanDir, root, bidsKeys);
    if isempty(ids{1}) || isempty(ids{3})
        warnings{end+1} = 'incomplete_bids_identity'; %#ok<AGROW>
    end
    conf = [dir(fullfile(scanDir,'confounds_timeseries.tsv')); ...
            dir(fullfile(scanDir,'confounds_timeseries.csv'))];
    if numel(conf) > 1
        warnings{end+1} = 'ambiguous_confounds_files'; %#ok<AGROW>
    elseif isempty(conf)
        warnings{end+1} = 'missing_confounds'; %#ok<AGROW>
    else
        confPath = fullfile(scanDir, conf(1).name);
        try
            qcRows(end+1,:) = parseConfounds(confPath, scanKey, root, thresholds); %#ok<AGROW>
        catch ME
            warnings{end+1} = ['invalid_confounds_' ME.identifier]; %#ok<AGROW>
        end
    end
    if anyBold
        status = 'at_least_one_cleaned_image_present';
    elseif ~isempty(stages)
        status = 'provenance_only_no_image';
    else
        status = 'no_cleaned_sidecar';
    end
    scanRows(end+1,:) = [{scanKey,scanKey}, ids, ...
        {any(strcmp(stages,'auto')), any(strcmp(stages,'manual')), ...
        '', anyBold, numel(conf)==1, status, strjoin(warnings,';')}]; %#ok<AGROW>
end

result = struct('scan_count',size(scanRows,1), ...
    'source_count',size(sourceRows,1), 'qc_count',size(qcRows,1), ...
    'dry_run',dryRun, 'output_dir',outdir);
fprintf('Found %d acquisitions, %d stage provenance files, %d confounds.\n', ...
    result.scan_count, result.source_count, result.qc_count);
if dryRun
    fprintf('Dry run: no files written.\n');
    return
end
if ~isfolder(outdir)
    [ok,msg] = mkdir(outdir);
    if ~ok
        error('CICADA:Export:Write', 'Cannot create output directory: %s', msg);
    end
end
writeTSV(fullfile(outdir,'scan_manifest.tsv'),scanColumns,scanRows);
writeTSV(fullfile(outdir,'source_manifest.tsv'),sourceColumns,sourceRows);
writeTSV(fullfile(outdir,'scan_qc_summary.tsv'),qcColumns,qcRows);
fprintf('Created read-only source export in %s\n',outdir);
end

function p = canonicalPath(p)
% Resolve relative and dot-segment paths to make output containment safe.
% MATLAB Desktop normally provides its bundled JVM; fail closed if absent.
if ~usejava('jvm')
    error('CICADA:Export:Java', ...
        'This prototype requires MATLAB''s bundled JVM for safe path resolution.');
end
p = char(java.io.File(p).getCanonicalPath());
end

function scans = discoverScans(root)
scans = {};
subjects = dir(fullfile(root,'sub-*'));
for i=1:numel(subjects)
    if ~subjects(i).isdir, continue; end
    sub = fullfile(root,subjects(i).name);
    sessions = dir(fullfile(sub,'ses-*'));
    sessions = sessions([sessions.isdir]);
    if isempty(sessions)
        parents = {sub};
    else
        parents = arrayfun(@(x) fullfile(sub,x.name),sessions,'UniformOutput',false);
    end
    for j=1:numel(parents)
        entries = dirNonDots(parents{j});
        for k=1:numel(entries)
            if ~entries(k).isdir, continue; end
            scan = fullfile(parents{j},entries(k).name);
            if isfile(fullfile(scan,'confounds_timeseries.tsv')) || ...
                    isfile(fullfile(scan,'confounds_timeseries.csv')) || ...
                    ~isempty(dir(fullfile(scan,'cleaned','*_CICADA_*_bold.json')))
                scans{end+1} = scan; %#ok<AGROW>
            end
        end
    end
end
scans = sort(scans);
end

function items = dirNonDots(path)
items = dir(path);
items = items(~ismember({items.name},{'.','..'}));
end

function ids = bidsIdentity(stem, scanDir, root, keys)
ids = repmat({''},1,numel(keys));
parts = strsplit(relativePath(scanDir,root),'/');
if ~isempty(parts) && startsWith(parts{1},'sub-')
    subPart = parts{1};
    ids{1} = subPart(5:end);
end
if numel(parts)>1 && startsWith(parts{2},'ses-')
    sesPart = parts{2};
    ids{2} = sesPart(5:end);
end
scanName = parts{end};
segments = strsplit(scanName,'_');
ids{3} = segments{1}; % task label in CICADA's task directory naming.
for i=2:numel(segments)
    m = regexp(segments{i},'^([a-zA-Z]+)-(.+)$','tokens','once');
    if ~isempty(m)
        idx = find(strcmp(keys,m{1}),1);
        if ~isempty(idx), ids{idx} = m{2}; end
    end
end
% Prefer the complete acquisition identity from the BIDS-named sidecar.
tokens = regexp(stem, '(?:^|_)(sub|ses|task|run|acq|rec|echo|space|res|dir)-([^_]+)', 'tokens');
for i=1:numel(tokens)
    idx = find(strcmp(keys,tokens{i}{1}),1);
    if ~isempty(idx), ids{idx} = tokens{i}{2}; end
end
end

function v = nested(p,fields,default)
v = p;
for i=1:numel(fields)
    if ~isstruct(v) || ~isfield(v,fields{i})
        v = default; return;
    end
    v = v.(fields{i});
end
end

function n = nIDs(p,field)
sel = nested(p,{'ICSelection'},struct());
if ~isstruct(sel) || ~isfield(sel,field)
    n = NaN;
else
    n = numel(sel.(field));
end
end

function row = parseConfounds(path, scanKey, root, thresholds)
[~,~,ext] = fileparts(path);
if strcmpi(ext,'.tsv'), sep = sprintf('\t'); else, sep = ','; end
[fid,msg] = fopen(path,'rt');
if fid<0, error('CICADA:Export:Read', '%s',msg); end
cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
headerLine = fgetl(fid);
if ~ischar(headerLine)
    error('CICADA:Export:Confounds', 'Empty confounds file.');
end
names = strsplit(headerLine,sep,'CollapseDelimiters',false);
if numel(unique(names))~=numel(names)
    error('CICADA:Export:Confounds', 'Duplicated confounds column headers.');
end
fields = {'framewise_displacement','dvars','std_dvars','rmsd'};
indices = zeros(1,4);
for j=1:4
    x = find(strcmp(names,fields{j}),1);
    if ~isempty(x), indices(j)=x; end
end
motionCol = find(startsWith(names,'motion_outlier'));
nssCol = find(startsWith(names,'non_steady_state_outlier'));
vals = nan(0,4);
motionFlags = 0; nssFlags = 0; N = 0;
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    if isempty(line), continue; end
    N=N+1;
    parts = strsplit(line,sep,'CollapseDelimiters',false);
    if numel(parts) ~= numel(names)
        error('CICADA:Export:Confounds', 'Wrong column count at volume %d.',N);
    end
    one = nan(1,4);
    for j=1:4
        if indices(j)>0, one(j) = str2double(parts{indices(j)}); end
    end
    vals(N,:) = one; %#ok<AGROW>
    if ~isempty(motionCol) && any(str2double(parts(motionCol))>0)
        motionFlags=motionFlags+1;
    end
    if ~isempty(nssCol) && any(str2double(parts(nssCol))>0)
        nssFlags=nssFlags+1;
    end
end
fd = vals(:,1); dv = vals(:,2);
fd = fd(isfinite(fd)); dv = dv(isfinite(dv));
sd = vals(isfinite(vals(:,3)),3);
rm = vals(isfinite(vals(:,4)),4);
warningList = {};
for j=1:4
    if indices(j)==0
        warningList{end+1} = ['missing_' fields{j}]; %#ok<AGROW>
    end
end
row = {scanKey, relativePath(path,root),sha256File(path),N,numel(names), ...
    numel(fd), safeMean(fd),safeMedian(fd),safeMax(fd), ...
    numel(dv),safeMean(dv),safeMedian(dv),safeMax(dv), ...
    safeMean(sd),safeMean(rm),numel(motionCol),motionFlags, ...
    numel(nssCol),nssFlags,'not_determined_from_confounds', ...
    strjoin(warningList,';')};
for j=1:numel(thresholds)
    count = sum(fd>thresholds(j));
    frac = NaN;
    if N>0, frac=count/N; end
    row = [row,{count,frac}]; %#ok<AGROW>
end
end

function v = safeMean(x)
if isempty(x),v=NaN;else,v=mean(x);end
end
function v = safeMedian(x)
if isempty(x),v=NaN;else,v=median(x);end
end
function v = safeMax(x)
if isempty(x),v=NaN;else,v=max(x);end
end

function s = relativePath(path,root)
if strcmp(path,root)
    s='.'; return
end
prefix=[root filesep];
if ~startsWith(path,prefix)
    error('CICADA:Export:Path', 'Expected file inside CICADA root: %s',path);
end
s=strrep(path(numel(prefix)+1:end),filesep,'/');
end

function hash = sha256File(path)
% MATLAB's bundled JVM, not an external Python/system-tool dependency.
hash='';
if ~usejava('jvm'),return;end
[fid,msg] = fopen(path,'rb');
if fid<0, error('CICADA:Export:Read', '%s',msg); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
md = java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes = fread(fid,1024*1024,'*uint8');
    if isempty(bytes),break;end
    md.update(typecast(bytes(:),'int8'));
end
digest = typecast(md.digest(),'uint8');
hash = lower(reshape(dec2hex(digest,2).',1,[]));
end

function writeTSV(path,header,rows)
if isfile(path),error('CICADA:Export:Safety','Refusing to overwrite %s',path);end
[fid,msg] = fopen(path,'wt');
if fid<0,error('CICADA:Export:Write','%s',msg);end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(header,sprintf('\t')));
for i=1:size(rows,1)
    cells = cell(1,numel(header));
    for j=1:numel(header)
        cells{j} = tsvText(rows{i,j});
    end
    fprintf(fid,'%s\n',strjoin(cells,sprintf('\t')));
end
end

function s=tsvText(x)
if islogical(x)
    s=lower(mat2str(x));
elseif isnumeric(x)
    if isempty(x) || (isscalar(x) && isnan(x))
        s='';
    elseif isscalar(x)
        s=num2str(x,'%.15g');
    else
        s='';
    end
elseif ischar(x)
    s=x;
elseif isstring(x) && isscalar(x)
    s=char(x);
else
    s='';
end
s=strrep(s,sprintf('\t'),' ');
s=strrep(s,sprintf('\r'),' ');
s=strrep(s,sprintf('\n'),' ');
end
