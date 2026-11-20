function result = cicada_research_export(cfg)
% CICADA_RESEARCH_EXPORT Optional downstream research snapshot.
% MATLAB-only development integration; NO changes to Auto/Manual/Group.
%
% cfg.cicada_root     required; portable CICADA derivatives root
% cfg.output_dir      required for writes; must be a NEW empty directory
% cfg.dry_run         optional, default true
% cfg.group_root      optional; existing Group CICADA QC root
% cfg.fd_thresholds   optional; e.g. [0.2 0.5], descriptive only
% cfg.review_log      optional; EXTERNAL persistent human decisions TSV;
%                     never modified by this function
% cfg.mask_scan_keys  optional, EXPLICIT set of scan keys; empty=skip masks
% cfg.dataset_id      optional public non-identifying dataset label
%
% All NIfTI, fMRIPrep-derived metadata, and CICADA inputs are READ ONLY.
% Writes solely into new cfg.output_dir (QC subdirectory + optional masks/).
% This is not a BIDS Derivatives compliance guarantee, a QC adjudicator,
% a Group ICA inclusion filter, or an inferential task GLM.
if nargin~=1 || ~isstruct(cfg) || ~isscalar(cfg) || ...
        ~isfield(cfg,'cicada_root') || isempty(cfg.cicada_root)
    error('CICADA:ResearchExport:Config','Provide cfg.cicada_root.');
end
root=canonicalPath(char(cfg.cicada_root));
if ~isfolder(root)
    error('CICADA:ResearchExport:Root','Missing CICADA derivatives root: %s',root);
end
dryRun=true;
if isfield(cfg,'dry_run'),dryRun=logical(cfg.dry_run);end
if ~isscalar(dryRun)
    error('CICADA:ResearchExport:Config','dry_run must be scalar.');
end
out='';
if isfield(cfg,'output_dir') && ~isempty(cfg.output_dir)
    out=canonicalPath(char(cfg.output_dir));
end
if ~dryRun && isempty(out)
    error('CICADA:ResearchExport:Config','output_dir required when dry_run=false.');
end
if ~isempty(out)
    assertDisjoint(out,root,'CICADA root');
    if isfolder(out) && ~isempty(nonDotEntries(out))
        error('CICADA:ResearchExport:Safety','Refuse nonempty output folder: %s',out);
    end
end
groupRoot='';
if isfield(cfg,'group_root') && ~isempty(cfg.group_root)
    groupRoot=canonicalPath(char(cfg.group_root));
    if ~isfolder(groupRoot)
        error('CICADA:ResearchExport:GroupRoot','Configured Group root does not exist: %s',groupRoot);
    end
    if ~isempty(out),assertDisjoint(out,groupRoot,'Group CICADA root');end
end
keys=string.empty(0,1);
if isfield(cfg,'mask_scan_keys') && ~isempty(cfg.mask_scan_keys)
    keys=string(cfg.mask_scan_keys(:));
end
if any(ismissing(keys)) || any(strlength(keys)==0) || ...
        numel(unique(keys))~=numel(keys)
    error('CICADA:ResearchExport:Config', ...
        'mask_scan_keys must be unique nonempty acquisition identifiers.');
end
datasetID='unspecified';
if isfield(cfg,'dataset_id') && ~isempty(cfg.dataset_id)
    datasetID=char(string(cfg.dataset_id));
    if numel(datasetID)>128 || any(datasetID==sprintf('\n')) || ...
            any(datasetID==sprintf('\r'))
        error('CICADA:ResearchExport:Config','Invalid dataset_id.');
    end
end
fprintf('\nCICADA source root: %s\n',root);
fprintf('Research export: %d selected masks; Group root %s.\n', ...
    numel(keys),ternary(isempty(groupRoot),'not specified','specified'));

% Preflight source metadata and ALL explicitly selected mask geometries
% before creating an output. This prevents most avoidable partial exports.
qcCfg=struct('cicada_root',root,'dry_run',true);
if isfield(cfg,'fd_thresholds'),qcCfg.fd_thresholds=cfg.fd_thresholds;end
if ~isempty(groupRoot),qcCfg.group_root=groupRoot;end
qcPreview=cicada_qc_full_export_v0_5(qcCfg);
maskPreview=[];
if ~isempty(keys)
    maskCfg=struct('cicada_root',root,'scan_keys',keys,'dry_run',true);
    maskPreview=cicada_mask_coverage_v0_1(maskCfg);
end
result=struct('dry_run',dryRun,'output_dir',out, ...
    'qc',qcPreview,'mask',maskPreview,'dataset_id',datasetID);
if dryRun
    fprintf('Research export preflight complete. No files written.\n');
    return
end
if ~isfolder(out)
    [ok,msg]=mkdir(out);
    if ~ok,error('CICADA:ResearchExport:Write','%s',msg);end
end
% All child folders must remain NEW and nonempty outputs are never reused.
qcCfg.dry_run=false;
qcCfg.output_dir=fullfile(out,'qc');
if isfield(cfg,'review_log') && ~isempty(cfg.review_log)
    qcCfg.review_log=cfg.review_log;
end
qcResult=cicada_qc_full_export_v0_5(qcCfg);
maskResult=[];
if ~isempty(keys)
    maskCfg.dry_run=false;
    maskCfg.output_dir=fullfile(out,'masks');
    maskResult=cicada_mask_coverage_v0_1(maskCfg);
end
provenance=struct();
provenance.ExportSchemaVersion='0.7-development';
provenance.Producer='cicada_research_export';
provenance.CreatedLocal=char(datetime('now','Format','yyyyMMdd_HHmmss'));
% Preflight and export re-enumerate source files. Counts may change if
% Auto/Manual CICADA is still producing outputs. An unchanged count is NOT
% proof of unchanged file contents; do not certify this as a frozen study.
provenance.PreflightInventoryCounts=struct('Acquisitions',qcPreview.scan_count, ...
    'StageSidecars',qcPreview.source_count,'Confounds',qcPreview.qc_count);
provenance.ExportInventoryCounts=struct('Acquisitions',qcResult.scan_count, ...
    'StageSidecars',qcResult.source_count,'Confounds',qcResult.qc_count);
invChange = qcPreview.scan_count~=qcResult.scan_count || ...
    qcPreview.source_count~=qcResult.source_count || ...
    qcPreview.qc_count~=qcResult.qc_count;
provenance.InventoryCountChangedBetweenPasses=logical(invChange);
provenance.IsFrozenManuscriptSnapshot=false;
provenance.SnapshotStatus='development_snapshot_not_a_frozen_cohort';
if invChange
    warning('CICADA:ResearchExport:ChangingInventory', ...
        ['Acquisition/sidecar/confounds counts changed between preflight ', ...
         'and export. Re-export after processing finishes for a final snapshot.']);
end
if ~isempty(keys)
    maskChanged=~isequal(maskPreview.scan_count,maskResult.scan_count) || ...
        ~isequal(maskPreview.grid_size,maskResult.grid_size) || ...
        maskPreview.voxels_in_union~=maskResult.voxels_in_union || ...
        maskPreview.voxels_in_all~=maskResult.voxels_in_all;
    provenance.MaskAggregateChangedBetweenPasses=logical(maskChanged);
    if maskChanged
        warning('CICADA:ResearchExport:ChangingMasks', ...
            'Selected mask aggregates changed between preflight and export.');
    end
else
    provenance.MaskAggregateChangedBetweenPasses=false;
end
provenance.DatasetId=datasetID;
provenance.DataRootReference='cicada_root (supply path after transfer)';
provenance.GroupRootProvided=~isempty(groupRoot);
provenance.MaskScanKeys=cellstr(keys);
provenance.NoInputFilesModified=true;
provenance.QCAcquisitions=qcResult.scan_count;
provenance.QCStageSummaries=qcResult.stage_summary_count;
provenance.QCGroupIndexedRuns=qcResult.group_run_count;
provenance.MaskAcquisitions=numel(keys);
writeNewText(fullfile(out,'export_provenance.json'), ...
    [jsonencode(provenance),sprintf('\n')]);
writeNewText(fullfile(out,'README.txt'),sprintf([ ...
    'CICADA MATLAB research export v0.7 (development snapshot)\n', ...
    'Source: a separate CICADA derivatives root; no BOLD copies.\n', ...
    'QC tables: qc/; metadata-only HTML: qc/qc_snapshot_v0_5/qc_report.html\n', ...
    'Optional scan-mask maps: masks/ (scan-count denominator only).\n', ...
    'Portable source references in TSVs are relative to cicada_root.\n', ...
    'Original machine paths are not needed for reading the lightweight exports.\n', ...
    'To locate source NIfTIs on another machine, provide the new cicada_root.\n', ...
    'Review template is NOT an approval decision. Store edited decisions externally.\n', ...
    'Source inventory can change during active Auto/Manual runs; freeze later.\n', ...
    'No group/scan/ROI exclusion or calibrated inference is performed.\n']));
result.inventory_count_changed=invChange;
result.qc=qcResult;
result.mask=maskResult;
fprintf('Integrated research snapshot written under %s\n',out);
end
function p=canonicalPath(p)
if ~usejava('jvm')
    error('CICADA:ResearchExport:Java','MATLAB bundled JVM is required.');
end
p=char(java.io.File(p).getCanonicalPath());
end
function assertDisjoint(out,root,label)
if strcmp(out,root) || startsWith(out,[root filesep]) || ...
        startsWith(root,[out filesep])
    error('CICADA:ResearchExport:Safety', ...
        'Export folder must not equal, contain, or be within %s.',label);
end
end
function s=ternary(flag,a,b)
if flag,s=a;else,s=b;end
end
function items=nonDotEntries(p)
items=dir(p);
items=items(~ismember({items.name},{'.','..'}));
end
function writeNewText(p,s)
if isfile(p),error('CICADA:ResearchExport:Safety','Refuse overwrite: %s',p);end
[fid,msg]=fopen(p,'wt');
if fid<0,error('CICADA:ResearchExport:Write','%s',msg);end
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',s);
end
