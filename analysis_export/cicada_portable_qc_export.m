function result = cicada_portable_qc_export(cfg)
% CICADA_PORTABLE_QC_EXPORT Independent read-only-source MATLAB QC export.
% Calls the tested v0.2 exporter, then adds stage comparison metrics and
% Group QC run records without changing any CICADA processing stage.
% Required: cfg.cicada_root; for writes cfg.output_dir (new, outside roots).
% Optional: cfg.group_root; cfg.fd_thresholds; cfg.dry_run (default true).
if nargin ~= 1 || ~isstruct(cfg) || ~isfield(cfg,'cicada_root')
    error('CICADA:Export:Config','Provide cfg.cicada_root.');
end
if ~isfield(cfg,'dry_run'), cfg.dry_run = true; end
if ~isfield(cfg,'group_root'), cfg.group_root = ''; end
if ~cfg.dry_run && ~isempty(cfg.group_root) && isfolder(cfg.group_root)
    % Do not place exports within Group's managed source directories.
    groupPath = char(java.io.File(char(cfg.group_root)).getCanonicalPath());
    outPath = char(java.io.File(char(cfg.output_dir)).getCanonicalPath());
    if strcmp(outPath,groupPath) || startsWith(outPath,[groupPath filesep])
        error('CICADA:Export:Safety','Output cannot be inside Group source root.');
    end
end
result = cicada_scan_qc_export(cfg);
if cfg.dry_run
    fprintf('Detailed stage/Group export also deferred in dry run.\n');
    return
end
extra = cicada_qc_detail_export(cfg);
result.stage_qc_metric_count = extra.stage_qc_metric_count;
result.group_run_count = extra.group_run_count;
end
