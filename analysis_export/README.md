# CICADA optional analysis export (MATLAB-only, development v0.7)

This folder is designed to be copied **as a new folder** to the CICADA repository root, alongside `roi/` and `task_glm/`. It is **not** part of published CICADA v1.4.0 and does not modify AutoCICADA, Manual CICADA, Group CICADA, their outputs, or launch wrappers. No Python dependency. It reads the portable CICADA derivatives (`sub-*`, copied confounds and sidecars) and optionally an existing Group QC root; an fMRIPrep root is not required.

The sole recommended public entry point is `cicada_research_export(cfg)`. Older helper names carry version suffixes for traceability; use only the public entry point for new study scripts. This is a metadata and mask snapshot exporter, **not** an image-based ICA HTML report, spatial atlas resampler, connectivity estimator, denoiser, or calibrated statistical inferential tool.

## Configuration

Required: `cfg.cicada_root` is the CICADA subject-derivatives root with `sub-*` folders. Default: `cfg.dry_run=true`; this validates inputs without writing. For an explicit write set `cfg.dry_run=false` and `cfg.output_dir` to a **new empty folder outside** the CICADA and Group source roots. Optional `cfg.fd_thresholds=[0.2 0.5]` yields descriptive FD summaries, not censoring. Optional `cfg.group_root` indexes existing Group provenance and QC (not needed before Group processing). Optional `cfg.review_log` points to a separate persistent edited review TSV; its original file is never overwritten. Optional `cfg.mask_scan_keys` explicitly selects aligned `funcmask_constrained` masks for a 3D voxel-count/fraction summary; with no keys mask export is skipped. Optional `cfg.dataset_id` sets a harmless textual label.

```matlab
repo = '/Users/keithdodd/GitHub/CICADA';
addpath(fullfile(repo,'analysis_export'),'-begin');
root = strtrim(fileread(fullfile(getenv('HOME'),'Downloads', ...
    'CICADA_last_selected_derivatives_root.txt')));
cfg = struct('cicada_root',root,'dry_run',true,'fd_thresholds',[0.2 0.5], ...
    'dataset_id','awesome-development');
preview = cicada_research_export(cfg);
```

Use `cfg.mask_scan_keys` only when the scan cohort is explicitly specified. The denominator counts **scan acquisitions**, not participants. The output is a reference dataset, not a universal group/ROI-analysis exclusion mask. Identically sized NIfTIs with mismatched affine are refused; no resampling is performed. For ROI extraction, continue to use the existing `roi/cicada_roi_timeseries(cfg)` with appropriately aligned ROIs and subject-level mask.

## Output

`qc/`: scan/source/QC TSVs, stage metric tables, Auto/Manual review template, optional Group index, `qc_snapshot_v0_5/` summary HTML and cross-checks. `masks/`: optional count/fraction NIfTIs plus explicit manifest and denominator. Root: `README.txt`, `export_provenance.json` (version, dataset ID, counts before/after, warning indicators).

**Snapshot limitation**: While Auto or Manual CICADA is running, source outputs can appear or change during the export. The code now records preflight/export inventory counts and warns if they differ. Even equal counts do NOT establish that file contents have been frozen. `IsFrozenManuscriptSnapshot` is deliberately false; final research/manuscript outputs should be refreshed after the selected cohort and processing are finalized. Keep source images and their saved producer provenance. `Git.Dirty` in a sidecar is not a processing-failure decision.

Human review decisions should be preserved outside generated snapshot folders in a durable, user-owned TSV. The generated review template is always initially pending; never substitute it for a completed Manual review.

## Tests

```matlab
repo = '/Users/keithdodd/GitHub/CICADA';
addpath(fullfile(repo,'analysis_export'),'-begin');
addpath(fullfile(repo,'analysis_export','tests'),'-begin');
test_cicada_research_export_v0_7
```

This existing end-to-end synthetic fixture tests metadata export, no-write preview, optional group indexing and synthetic NIfTI mask aggregation. Run it first; then run a live **dry run** on a CICADA derivatives root. MATLAB v0.7 synthetic integration and real-data dry-run tests passed on November 19, 2026. Full real-data Group QC indexing remains to be validated. Source release remains v1.4.0; inspect new files in GitHub Desktop, commit only after review, and do not automatically push or create a tag.
