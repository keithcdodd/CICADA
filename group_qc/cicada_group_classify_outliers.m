function [F, boldfreq_highfreq] = cicada_group_classify_outliers( ...
    final_qc_table, task_event_file_exist_list, ...
    poorly_improved_list, improvement_screen_failed_list)
% CICADA_GROUP_CLASSIFY_OUTLIERS  Source-equivalent Group cohort QC flags.
% Development v0.1: transcribed from cicada_group_qc.m at source
% CICADA(5).zip, Group source lines 933-1018 (2026-11-21).
%
% Inputs must be aligned to SUCCESSFULLY QC-PROCESSED rows, not input
% requests. task_event_file_exist_list is a cell array of logical scalars;
% the original source enters task mode if ANY processed scan has events.
% Poorly-improved and failure lists are 1xN logical cell arrays.
%
% F contains every legacy Group_QC diagnostic flag and cicada_outliers;
% boldfreq_highfreq is also returned for legacy table compatibility.
% This is QC classification, NOT an inferential statistical test.

assert(istable(final_qc_table), 'Expected a QC table.');
n = height(final_qc_table);
assert(n>0,'Group classifier requires at least one processed QC scan.');
assert(iscell(task_event_file_exist_list) && ...
    iscell(poorly_improved_list) && ...
    iscell(improvement_screen_failed_list), ...
    'Expected original logical cell-array inputs.');
assert(numel(task_event_file_exist_list) == n && ...
    numel(poorly_improved_list) == n && ...
    numel(improvement_screen_failed_list) == n, ...
    'Group cohort flags are not aligned to QC rows.');
assert(all(cellfun(@(x) islogical(x) && isscalar(x), ...
    task_event_file_exist_list)), ...
    'Each processed scan must have an explicit logical task-event flag.');
assert(all(cellfun(@(x) islogical(x) && isscalar(x), ...
    poorly_improved_list)) && ...
    all(cellfun(@(x) islogical(x) && isscalar(x), ...
    improvement_screen_failed_list)), ...
    'Improvement flags must be scalar logicals for every processed scan.');
assert(all(cell2mat(task_event_file_exist_list) == ...
    task_event_file_exist_list{1}), ...
    'Mixed event-present/rest scans must not share a Group QC reference cohort.');
assert(all(ismember({'BOLDfreq','Highfreq'}, ...
    final_qc_table.Properties.VariableNames)), ...
    'Missing legacy spectral QC columns.');
assert(all(isfinite(final_qc_table.BOLDfreq(:))) && ...
    all(isfinite(final_qc_table.Highfreq(:))) && ...
    all(final_qc_table.Highfreq(:)>0), ...
    'Nonfinite or nonpositive Highfreq prevents interpretable spectral ratios.');
F = struct();
boldfreq_highfreq = final_qc_table.BOLDfreq ./ final_qc_table.Highfreq;

    % Number of total ICs (if very low -- bad data all round)
    F.low_number_total_ics = (isoutlier(final_qc_table.number_total_ics, "median")) & (final_qc_table.number_total_ics < mean(final_qc_table.number_kept_ics));
    % Low GM coverage, regular and jaccard 'gm_coverage_by_signal', 'signal_overlap_with_gm'
    F.low_gm_coverage_by_signal = (isoutlier(final_qc_table.gm_coverage_by_signal, "median")) & (final_qc_table.gm_coverage_by_signal < mean(final_qc_table.gm_coverage_by_signal));
    F.low_signal_overlap_with_gm = (isoutlier(final_qc_table.signal_overlap_with_gm, "median")) & (final_qc_table.signal_overlap_with_gm < mean(final_qc_table.signal_overlap_with_gm));
    F.low_gm_jaccard = ...
        (isoutlier(final_qc_table.gm_signal_jaccard, "median")) & ...
        (final_qc_table.gm_signal_jaccard < ...
         mean(final_qc_table.gm_signal_jaccard));

    % Fraction Signal Variance Kept (low would suggest there are very few good
    % number of ICs (too swamped by noise) and it does not explain much of the data):
    F.low_ics_labeled_signal = (final_qc_table.number_kept_ics < 3); % If number kept ICs is less than 3, it cannot be good. And this is an extremely lenient cut off.
    F.low_fraction_signal_variance_kept = (isoutlier(final_qc_table.fraction_signal_variance_kept, "median")) & (final_qc_table.fraction_signal_variance_kept < mean(final_qc_table.fraction_signal_variance_kept));

    % Signal (The kept ICs should contain a fair amount of GM/Signal region
    % overlap)
    F.low_GM = (isoutlier(final_qc_table.GM, "median")) & (final_qc_table.GM < mean(final_qc_table.GM));

    % Smoothing
    F.low_Smoothing = (isoutlier(final_qc_table.Smoothing_Retention, "median")) & (final_qc_table.Smoothing_Retention < mean(final_qc_table.Smoothing_Retention));

    % BOLD freq / highfreq ratio
    F.low_boldfreq_highfreq_ratio = (isoutlier(boldfreq_highfreq, "median")) & (boldfreq_highfreq < mean(boldfreq_highfreq));

    % Power/frequency Overlap
    % if task data, take into account task power overlap
    F.low_general_power_overlap = (isoutlier(final_qc_table.general_power_overlap, "median")) & ...
        (final_qc_table.general_power_overlap < mean(final_qc_table.general_power_overlap));

    if sum(cell2mat(task_event_file_exist_list)) > 0 % so there are task event files!
        fprintf('Found task event files, so using best task power overlap.\n')
        F.low_besttask_power_overlap = (isoutlier(final_qc_table.besttask_power_overlap, "median")) & ...
        (final_qc_table.besttask_power_overlap < mean(final_qc_table.besttask_power_overlap));

        F.low_best_power_overlap_norm = (isoutlier(final_qc_table.best_power_overlap_norm, "median")) & ...
        (final_qc_table.best_power_overlap_norm < mean(final_qc_table.best_power_overlap_norm));

        F.low_power_overlap = F.low_general_power_overlap | F.low_boldfreq_highfreq_ratio | F.low_besttask_power_overlap;
    else
        % else it is resting state
        fprintf('No Task event files. Assumed to be resting state.\n')
        F.low_power_overlap = F.low_general_power_overlap;
    end


    % High DVARS_Corr
    F.high_DVARS_corr = (isoutlier(abs(final_qc_table.DVARS_GM_mean_abs_corr), "median")) & (abs(final_qc_table.DVARS_GM_mean_abs_corr) > median(abs(final_qc_table.DVARS_GM_mean_abs_corr)));

    % High FD_Corr
    F.high_FD_corr = (isoutlier(abs(final_qc_table.FD_GM_mean_abs_corr), "median")) & (abs(final_qc_table.FD_GM_mean_abs_corr) > median(abs(final_qc_table.FD_GM_mean_abs_corr)));

    % if the mean is above 0.15 in both, it often looks bad in QC!
    F.high_retained_motion = (abs(final_qc_table.DVARS_GM_mean_abs_corr) >= 0.15) | (abs(final_qc_table.FD_GM_mean_abs_corr) >= 0.15); % 0.15 is when QC plots tend to really break down visually. This is still liberally keeping data.


    % Low GM_NotGM_mean_var_prop (high GM variance and low NotGM variance
    % would occur in high signal and low noise data)
    % GM_NotGM_mean_var_prop is GM temporal variance divided by
    % NotGM temporal variance
    F.low_GM_NotGM_mean_var_prop = (isoutlier(final_qc_table.GM_NotGM_mean_var_prop, "median")) & (final_qc_table.GM_NotGM_mean_var_prop < median(final_qc_table.GM_NotGM_mean_var_prop));


    % combine to get overall outliers
    %F.cicada_outliers = logical(F.low_number_total_ics + ...
    %    F.low_fraction_signal_variance_kept + F.low_GM + ...
    %    F.low_Smoothing + F.low_power_overlap + ...
    %    F.low_gm_coverage_by_signal + F.low_signal_overlap_with_gm + F.low_gm_jaccard);

    % Selected-cleaning warning versus exclusion screening are distinct.
    % For Manual: exclude for poor improvement only when both Auto and
    % Manual classifications fail this same IC-feature screen.
    F.poorly_improved = cell2mat(poorly_improved_list)';
    F.improvement_screen_failed = cell2mat(improvement_screen_failed_list)';

    % Other QC criteria assess the actually selected cleaned data.
    % The improvement screen prevents a manual reclassification from
    % rejecting a scan solely because one IC-feature metric decreased
    % when the Auto classification passed the same screen.
    cicada_outliers = logical(F.high_retained_motion + F.low_gm_jaccard + F.low_GM_NotGM_mean_var_prop + F.low_power_overlap + F.low_boldfreq_highfreq_ratio + F.low_ics_labeled_signal + F.improvement_screen_failed);
    F.cicada_outliers = cicada_outliers;
end
