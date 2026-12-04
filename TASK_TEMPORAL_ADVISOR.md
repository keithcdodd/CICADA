# Task temporal-processing advisor

CICADA can assess polynomial detrending and frequency filtering for task fMRI using acquisition timing and modeled task responses. The advisor is optional decision support: it does not apply its suggested processing parameters, classify ICs, or estimate task significance. It may be used independently of CICADA denoising.

## Requirements and inputs

MATLAB with Signal Processing Toolbox; add CICADA `helper_functions` and `task_glm/helper_functions` to the path. The assessment itself does not require FSL, MELODIC or BOLD voxel arrays. Use an acquisition-specific TR (seconds), number of samples, event schedule and verified processed-BOLD sampling reference. A simple events TSV must contain onset, duration and trial_type only; other design columns require an explicitly supplied design rather than being silently ignored. A supplied raw task-only design is accepted for canonical-only diagnostics, not a balanced recommendation. The investigator remains responsible for event-clock alignment and acquisition eligibility.

For a standalone fMRIPrep example, see `example_CICADA_flow/example_code/example_task_temporal_advisor.m`. Set paths to the corresponding BOLD, sidecar and events files. The example reads the image header, not the BOLD voxel array. A scalar sampling phase or explicit sample-time vector can be supplied when independently established. Multiple acquisition structs can be assessed together. Existing Auto CICADA acquisitions can be assessed retrospectively using a roster table with `ScanKey`, `ScanDir`, `EventsFile`, `Selected`, without rerunning ICA.

## Within CICADA

Auto CICADA writes a timestamped acquisition-level assessment under `task_temporal_assessment` when a task events file is available. Assessment failure does not invalidate successful denoising. Set `TaskTemporalAssessment=false` in the optional timing/support options struct to skip it.

Group CICADA accepts optional trailing arguments `task_temporal_mode` and `task_temporal_options` after the existing arguments (see `cicada_group_qc.m` signature). Modes:

- `auto` (default): assess when events are supplied; leave processing settings unchanged.
- `off`: skip assessment.
- `preflight`: write a task assessment and return before image processing.
- `assess`: assess during normal Group processing, or link an existing shared assessment.

For a common setting across runs, assess the complete intended acquisition roster with the standalone entry point first. Then provide its `assessment.json` as `task_temporal_options.SharedAssessment` in each run-specific Group job. The selected acquisitions must match the saved design and timing metadata fingerprints. Use fresh output names. Missing/invalid selected acquisitions prevent a complete cohort suggestion; explicitly excluded acquisitions are documented separately. Resting-state acquisitions without task events bypass the advisor. Existing resting-state processing parameters are not changed.

Example for the foodpics development data ONLY (not universal recommendations): `detrended_degree=3; fpass=[0 0.18];` with matched cleanup. To explicitly record acceptance, set `task_temporal_options.Decision="accepted"; task_temporal_options.Setting="d3_lp_0.18";` with the verified saved assessment path. To record an evaluated different configuration, use `Decision="alternative"` and its exact setting ID; `Rationale` is optional. The requested parameters must agree with the explicit decision. Matching an advisor suggestion without recording acceptance does not establish advisor-informed selection.

## How to read the results

The balanced suggestion uses a documented provisional policy, not a universally optimal cutoff. The default screen requires at least 95% modeled energy relative to quadratic detrending, 95–105% incremental energy relative to the same-degree unfiltered transform, and no more than 10% incremental waveform distortion. The engine identifies candidates within 1% of the best compatible worst-case scenario-relative matched-OLS estimation MSE score, then maximizes minimum modeled nuisance suppression. The score averages squared coefficient error across orthonormal modeled task directions, conditional on a correctly specified model and hypothetical nuisance covariance. The exact candidate grid, scenario definitions, metadata and versioned source hashes are recorded with the assessment.

Conservative and aggressive profiles are nearby valid alternatives in the same degree/filter family, when available. Conservative favors greater modeled preservation with less suppression and no worse reference error; aggressive offers stronger suppression and can lie outside the balanced policy. Neither is an independent optimum. The full candidate table includes nonselected alternatives. Pareto membership, paired error changes, threshold sensitivity and exploratory knee stability inform interpretation; there may be no stable global elbow. Do not interpret the balanced profile as proof of physiological signal/noise separation.

- Nuisance suppression: minimum modeled energy removed relative to mean removal, across the modeled scenarios.
- Worst reference MSE: maximum scenario-specific coefficient MSE ratio relative to quadratic detrending without filtering; 1 is equality with that reference. This is not the same as robust regret relative to a scenario oracle.
- Total task energy: worst-direction retained energy relative to mean removal. Incremental energy and waveform distortion isolate the additional filter after the same-degree detrending operation. These summaries need not refer to the same direction or scenario and are not interchangeable percentage units.

The primary `assessment.png` displays the profiles and comparative candidates, `profiles.csv` lists the available profiles, and `candidate_filters.csv` / `candidate_decision_diagnostics.csv` retain complete numerical results. Detailed reports also include `frontier.png`, `paired_lowpass.csv`, `knee_sensitivity.csv`, and `tolerance_ladder.csv`. `coverage.csv` and `assessment.json` preserve acquisition coverage and the model/policy assumptions. Auto uses a compact report. Figure-generation failures are reported without discarding numeric results.

## Applying settings and analysis limitations

Apply parameters explicitly in Group CICADA or a separate temporal-processing step, with correct TR, aligned mask, new output location, and processing-history checks. The existing `cicada_temporal_transform` and `detrend_filter_smooth` helpers can be used for external or already-denoised data. Matched Group processing transforms the original BOLD and full ICA mixing matrix before nonaggressive regression; filtering a previously cleaned image is a different combined operator. Avoid unintentional double filtering. Match design and covariance to actual processing. The degree 0–5 task GLM extension has fixed-operator reconstruction and producer preflight evidence; this does not certify full fitting/export or data-adaptive ICA statistical inference for arbitrary acquisitions. Degree zero with no filter may use the original-data GLM route because no matched Group recipe is produced in that case.

Methods output should separately report assessment, explicit selection and verified applied processing. If provenance is missing, stale, mismatched or not verified for a cache-reused result, do not attribute the applied settings to the advisor. The scientific stress tests use hypothetical task and nuisance models, not measured ground-truth noise. No universal optimality, false-positive calibration, or task-connectivity preservation has been established.
