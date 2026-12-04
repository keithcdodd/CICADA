# CICADA v1.5.0

**Status:** Draft for the next numbered release; not yet tagged or published.  
**Prepared:** December 4, 2026  
**Reviewed code checkpoint:** `7b4c4d8` (Integrate task temporal advisor and generalized matched GLM support)  
**Comparison:** [`v1.4.0...7b4c4d8`](https://github.com/keithcdodd/CICADA/compare/v1.4.0...7b4c4d8)

This proposed release improves **task-specific temporal processing, Group QC/review reporting, and reproducible first-level task analysis**. It adds a task temporal-processing advisor that can be used with or independently of CICADA denoising. Recommendations do not automatically change processing settings. The existing resting-state defaults and core IC classification/denoising approach are retained.

## Added and improved

### Task temporal-processing advisor

- Added `cicada_task_temporal_advisor.m`, a shared MATLAB assessment interface for fMRIPrep/preprocessed data, acquisition-specific event schedules, supplied task designs, and existing CICADA acquisitions. The assessment itself requires MATLAB and Signal Processing Toolbox, but not FSL, MELODIC, or BOLD voxel arrays.
- Evaluates candidate polynomial detrending degrees 0–5 and no-filter, low-pass, high-pass, and bandpass configurations, subject to acquisition geometry and candidate validity. Uses modeled HRF/task responses and hypothetical nuisance covariances to compare task preservation, modeled estimation error, and nuisance suppression. The grid and policy are documented in the assessment.
- Provides a **balanced** conditional suggestion under an explicit preservation policy, with conservative and aggressive neighboring alternatives when supported. Aggressive alternatives may fall outside that policy. No unique optimum or universally appropriate cutoff is assumed.
- Saves a primary decision figure, numerical candidate/profile tables, acquisition coverage, and reproducible assessment metadata. Detailed reports provide paired filter comparisons, Pareto diagnostics, tolerance and exploratory knee sensitivity. Numeric outputs are preserved if graphical export fails.
- Auto CICADA attempts an acquisition-level assessment when task events are supplied; Group CICADA assesses supplied task events by default. Optional Group modes support assessment-only preflight, ordinary processing with assessment, and disabling assessment. Resting-state acquisitions without task events bypass the advisor. The actual detrending/filtering parameters remain explicit user choices.
- Supports shared cohort assessments across separately processed task runs, verifies selected acquisition metadata, and records explicit acceptance or alternative selection. Missing or ambiguous selected timing/events can prevent a complete cohort suggestion; an assessment without a recorded decision is not evidence of advisor-informed processing.
- Added `TASK_TEMPORAL_ADVISOR.md` and `example_CICADA_flow/example_code/example_task_temporal_advisor.m`. External or previously denoised data may be processed using existing temporal-processing helpers; sequential filtering of cleaned BOLD and matched Group cleanup are not interchangeable operators.

### Group QC, review and Methods reporting

- The post-v1.4.0 Group QC workflow adds a QC-first pathway, staged IC review, refreshed QC after approved Manual changes, and improved dashboard and static review outputs. Reusable preparation/QC products and explicit scan identifiers help focus work on affected acquisitions rather than repeating unchanged calculations.
- Improves review-figure readability and scan identification, and provides `CICADA_group_review_attention.csv` to distinguish automatic flags from descriptive whisker observations. An inspection or unchanged acceptance is not a Manual denoising result; automatic flags are not universal analysis exclusions.
- Automatically exports editable `CICADA_methods_draft.txt` and `CICADA_methods_verification.txt` after Group QC or refresh. Distinguishes actual filter mode and settings, QC-only vs. Group ICA status, assessment vs. explicit selection, and verified application of an advisor-informed choice. Missing, stale, mismatched, or insufficient producer records prevent unsupported attribution. Final ICA status is refreshed after completion; the draft still requires researcher verification.

### Generalized experimental task GLM

- Extends supported polynomial drift degrees from 0–2 to 0–5, preserving the legacy quadratic basis. Group-matched analysis derives the degree from its verified producer recipe; a conflicting explicit degree is rejected.
- Adds rank-aware supported-space checks for the matched temporal operator, including safeguards against incorrect nuisance bases and ambiguous retained singular directions. Records the numerical rank policy and actual degree in analysis/export provenance.
- The experimental first-level companion remains distinct from CICADA denoising. Group-matched analysis requires verified matched producer records and unsmoothed, unscaled BOLD. Degree zero without filtering may use the original-data route. COPE/plug-in VARCOPE exports are not calibrated p/t/z inference; ROI extraction remains a separate companion.

## Continued behavior and scope

- Automatic/Manual CICADA remain the subject-level ICA classification and denoising workflows. Group CICADA remains a separate processing and QC step. No suggestion is applied merely because a report was generated, and a coincidental match is not explicit acceptance.
- The matched temporal cleanup default was introduced in v1.2.0, task timing/provenance in v1.3.0, and optional task-GLM/ROI companions in v1.4.0; this proposed release extends rather than reintroduces those features.
- Default processing parameters are unchanged by the advisor. Users should verify actual acquisition timing, event-clock alignment, input coverage, output geometry and preprocessing history. A task design provided without event/HRF sensitivity evidence is diagnostic-only. Avoid selecting pipelines based on statistical significance.

## Validation and limitations

At the reviewed checkpoint, targeted development and integration tests passed: 24/24 synthetic operator checks, 6/6 original-design preflights, 12/12 actual mixing-matrix checks, legacy quadratic-basis compatibility, and rejection of incorrect nuisance bases/ambiguous retained directions. Prior real FSL reconstruction tests on sampled voxel patches passed 12/12 across two foodpics runs and six processing settings. The advisor was tested on actual metadata (119 ready of 121 intended acquisitions in the development inventory), standalone equivalence, shared-assessment integrity, missing/stale metadata, resting-state bypass, and nonapplication of suggestions. The full Auto wrapper and ordinary matched Group QC smoke run on one acquisition passed, as did verified producer-linked GLM dry-run and Methods attribution. Final Group ICA Methods status branches were tested synthetically, not by a new Group MELODIC run. These are targeted regression and conditional model checks, not population-level validation or unconditional statistical calibration.

The advisor's nuisance/HRF stress scenarios are hypothetical; model-dependent results should not be treated as measurements of physiological noise, universal recommendations, or validated inference. Full fitting/export regression of the generalized Group-matched GLM and calibration under data-adaptive ICA selection remain future validation work. No task significance maps or second-level model validation are claimed here.

## Source comparison

The advisor milestone at `7b4c4d8` changed 30 paths (29 source files and the new advisor documentation), adding 1,439 and removing 51 lines relative to the tested pre-advisor main tree. These counts refer only to the advisor commit, not the complete proposed v1.4.0-to-next-tag comparison. The Group QC changes were merged earlier in PR #16. Before publishing, review the full tag-to-release diff, incorporate approved User Guide edits, choose the final version and tag, and update the publication date and commit ID. The release notes are a draft, not an assertion that a new numbered release exists.

See also: [CICADA repository](https://github.com/keithcdodd/CICADA), `CICADA_UserGuide.docx`, and `TASK_TEMPORAL_ADVISOR.md`.
