function result = cicada_qc_full_export_v0_5(cfg)
% CICADA_QC_FULL_EXPORT_V0_5 Single-entrypoint metadata-only export.
% MATLAB-only, reads portable CICADA derivatives (no separate fMRIPrep
% root), optional Group root. No image/denoising processing or changes.
% Uses the previously tested v0.3 and v0.4 stages, then v0.5 report.
%
% Required: cfg.cicada_root. For writing: cfg.output_dir (new empty folder).
% Optional: cfg.group_root, cfg.fd_thresholds, cfg.dry_run (default true).
% Optional: cfg.review_log -- external durable human-reviewed TSV; this
% is not overwritten. For a first run, defaults to a blank pending template
% generated inside the new export directory by v0.4.
if nargin~=1 || ~isstruct(cfg) || ~isfield(cfg,'cicada_root')
    error('CICADA:QCFull:Config','Need cfg.cicada_root.');
end
if ~isfield(cfg,'dry_run'),cfg.dry_run=true;end
result=cicada_portable_qc_export(cfg);
if cfg.dry_run
    fprintf('v0.5 summary/report deferred in dry run.\n');
    return
end
summary=cicada_qc_postprocess_v0_4(cfg.output_dir);
reportCfg=struct('export_dir',cfg.output_dir, ...
    'output_dir',fullfile(cfg.output_dir,'qc_snapshot_v0_5'));
if isfield(cfg,'review_log') && ~isempty(cfg.review_log)
    reportCfg.review_log=cfg.review_log;
end
report=cicada_qc_report_v0_5(reportCfg);
result.stage_summary_count=summary.stage_count;
result.report=report;
end
