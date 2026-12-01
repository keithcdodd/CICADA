function test_cicada_group_classify_contract_v01()
% Synthetic classifier contract: no MRI, no user cohort, no threshold tuning.
% Requires MATLAB with isoutlier. Does NOT establish clinical QC accuracy.
n=8;
T=table();
T.BOLDfreq=linspace(0.2,0.7,n)';
T.Highfreq=linspace(0.4,0.8,n)';
T.number_total_ics=(55:62)';
T.number_kept_ics=(10:17)';
T.gm_coverage_by_signal=linspace(0.2,0.4,n)';
T.signal_overlap_with_gm=linspace(0.1,0.3,n)';
T.gm_signal_jaccard=linspace(0.1,0.3,n)';
T.fraction_signal_variance_kept=linspace(0.4,0.6,n)';
T.GM=linspace(0.2,0.4,n)';
T.Smoothing_Retention=linspace(0.3,0.5,n)';
T.general_power_overlap=linspace(0.2,0.4,n)';
T.besttask_power_overlap=linspace(0.2,0.4,n)';
T.best_power_overlap_norm=linspace(0.2,0.4,n)';
T.DVARS_GM_mean_abs_corr=zeros(n,1);
T.FD_GM_mean_abs_corr=zeros(n,1);
T.FD_GM_mean_abs_corr(1)=0.16;
T.GM_NotGM_mean_var_prop=linspace(0.8,1.2,n)';
task=repmat({false},1,n);
poor=repmat({false},1,n);
fail=repmat({false},1,n);
[F,r]=cicada_group_classify_outliers(T,task,poor,fail);
assert(numel(r)==n && all(isfinite(r)) && ...
    isequal(r,T.BOLDfreq./T.Highfreq));
assert(F.high_retained_motion(1) && F.cicada_outliers(1));
assert(isequal(logical(F.cicada_outliers(:)), ...
    logical(F.high_retained_motion(:) | F.low_gm_jaccard(:) | ...
    F.low_GM_NotGM_mean_var_prop(:) | F.low_power_overlap(:) | ...
    F.low_boldfreq_highfreq_ratio(:) | F.low_ics_labeled_signal(:) | ...
    F.improvement_screen_failed(:))));

% The read-only QC refresh retains original classifier parity on the
% same synthetic data, without inferring Manual or downstream eligibility.
T.subject=string((101:108)');
T.session=repmat("01",n,1);
T.task=repmat("rest",n,1);
T.poorly_improved=false(n,1);
T.improvement_screen_failed=false(n,1);
T.cicada_outliers=logical(F.cicada_outliers(:));
T.image_keep=~T.cicada_outliers;
C=cicada_group_outlier_review_refresh(T,struct( ...
    'taskEventsPresent',false));
assert(C.SavedParity.SavedCohortFormulaMatches && ...
    isequal(C.QCTable.cicada_outliers,T.cicada_outliers) && ...
    C.Summary.FlagReviewCoverageSatisfied==false && ...
    contains(string(C.Summary.ReviewConvergenceScope), ...
        "Automatic flag review-history coverage"));

% Mixed task presence is invalid: otherwise ANY event switches all scans.
badTask=task;badTask{1}=true;
local_expect_fail(@()cicada_group_classify_outliers(T,badTask,poor,fail));
Tbad=T;Tbad.Highfreq(2)=0;
local_expect_fail(@()cicada_group_classify_outliers(Tbad,task,poor,fail));
Tbad=T;Tbad.BOLDfreq(3)=NaN;
local_expect_fail(@()cicada_group_classify_outliers(Tbad,task,poor,fail));
badTask=task;badTask{1}=1;
local_expect_fail(@()cicada_group_classify_outliers(T,badTask,poor,fail));

% A valid all-task cohort is accepted with the original task criteria.
task=repmat({true},1,n);
[Ftask,~]=cicada_group_classify_outliers(T,task,poor,fail);
assert(isfield(Ftask,'low_besttask_power_overlap'));
fprintf('PASS: Group classifier valid inputs and invalid cohort contracts.\n');
end

function local_expect_fail(f)
failed=false;
try, f(); catch, failed=true; end
assert(failed,'Expected invalid synthetic classifier input to fail.');
end
