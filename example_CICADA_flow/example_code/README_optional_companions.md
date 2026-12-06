# CICADA examples: where to start

Edit the paths and scan identifiers in each MATLAB example for your own data.
Start with one or two scans before running an entire study.

| What you want to do | Example |
| --- | --- |
| Denoise fMRIPrep images automatically | `example_fmriprep_auto_CICADA.m` |
| Specify input images directly | `example_Auto_CICADA.m` |
| Prepare cleaned images and review quality across scans | `example_Group_CICADA.m` |
| Inspect ICs and make selected manual changes | `example_Group_CICADA_Review.m` |
| Review individual scans independently | `example_Manual_CICADA.m` or `example_fmriprep_manual_CICADA.m` |

## Group CICADA

The Group example prepares images and calculates quality-control (QC) results.
Group ICA is optional (`run_group_ica=false` by default). Inspect the saved
QC figures and `group_qc_table.csv` before proceeding. Flags identify scans
for review and exclude them by default from Group ICA, not automatically
from every subsequent statistical analysis.

For task fMRI, the optional temporal advisor helps you choose detrending and
filtering settings. In the Group example, choose `temporal_advisor`:

- `manual`: use your own `detrended_degree` and `fpass` settings.
- `assess`: save a report without processing images. Review `profiles.csv`
  and `assessment.png`, choose settings and switch to `manual`.
- `automatic`: use the suggested settings and proceed. If there is no
  suggestion, choose settings yourself.

The advisor evaluates a model of task signal and noise; it does not establish
optimal settings or measure actual neural signal recovery. For several groups,
compare reports and choose common settings as appropriate. The optional
`example_task_temporal_advisor.m` also shows how to assess groups together or
assess data before CICADA. Keep the saved reports to document your decisions.

To include demographics or other measurements, supply a prepared CSV/XLSX or
MATLAB table with one row per subject and a text column named `subject`.
Select the relevant session and columns before supplying the table.

## Optional manual review

In the Group Review example, specify the original Group output and choose
`action='status'` to see the QC summary, or `action='review'` to open the
dashboard and inspect ICs in FSLeyes. Review records are created automatically
in a folder beside the original Group output (`<output_dirname>_IC_review`).
Reviewing every scan is not required. Selecting a scan or saving proposed
labels does not approve changes.

After approving changes, use `check_manual` and then `run_manual`. Use
`check_update` and then `update` to update QC. Enter the resulting folder name
in `updated_output_dirname` for the next review; leave the original
`output_dirname` unchanged so the same review records are reused. Keep both
original and updated QC results. Close review windows before processing.

Updating QC after Manual CICADA does not regenerate the full Group image
preparation. Run Group again when new prepared images are needed, including
for Group ICA or the Group-based task GLM if classifications have changed.

## Optional analysis tools (experimental)

| What you want to do | Example |
| --- | --- |
| Extract mean BOLD time series from ROIs | `example_ROI_CICADA.m` |
| Estimate task contrasts from a completed Group scan | `../../task_glm/examples/example_cicada_task_glm_group_matched.m` |
| Estimate task contrasts from original BOLD with ICA noise regressors | `../../task_glm/examples/example_cicada_task_glm_single.m` |
| Repeat first-level task analysis for several scans | `../../task_glm/examples/example_cicada_task_glm_batch.m` |

The ROI and GLM examples start with an input check (`cfg.dryRun=true`)
before fitting or exporting. Add only `roi/` or `task_glm/` to the MATLAB
path for these tools; their functions handle internal helper paths.

ROI extraction works with any aligned labeled atlas, binary mask or weighted
ROI image. It saves mean BOLD time series, usable voxel coverage and a record
of the inputs. The scan's `funcmask_constrained.nii.gz` is the default
analysis-quality mask for new unified runs; assess mask quality and coverage
in your data. Prefer unsmoothed images for small anatomical ROIs. Calculate
connectivity separately, deciding whether to retain task responses.

The Group-based task GLM requires a completed matched Group run with a saved,
verified per-scan processing record, polynomial detrending degree 0-5, no
spatial smoothing and no voxelwise scaling. It does not support older Group
outputs without this record or `legacy_sequential` processing. Both task GLM
approaches require a task design with verified timing. Contrast estimates
(COPE) and provisional variance estimates (VARCOPE) are experimental, not
calibrated t/z/p maps or group-level statistical inference. The Group GLM
example enables `cfg.allowGroupExport` only when you opt into export.

See `task_glm/README.md` and `roi/README.md` for detailed requirements and
scientific limitations.
