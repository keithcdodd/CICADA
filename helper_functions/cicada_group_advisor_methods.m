function [text,warningText,verified]=cicada_group_advisor_methods(Q)
% Read-only Methods evidence check. Producer begin/finish captured the small
% selection link. This is saved-record consistency, NOT a new image hash or
% numerical/inferential validation. Cache copies never acquire new claims.
text=""; warningText=""; verified=false;
if ~isfield(Q,'Provenance') || ~isfield(Q.Provenance,'TaskTemporalAdvisor'), return; end
try
    P=Q.Provenance.TaskTemporalAdvisor;
    if isempty(P.SharedLinkFile)
        if ~isempty(P.AssessmentFile) && isfile(P.AssessmentFile)
            A=jsondecode(fileread(P.AssessmentFile));
            if strcmp(A.Status,'conditional_suggestion')
                text="A task-specific temporal-processing assessment was generated using CICADA; no advisor-informed selection was recorded.";
            else
                warningText="Task temporal assessment did not yield a complete conditional suggestion.";
            end
        end
        return
    end
    link=char(P.SharedLinkFile); assert(isfile(link),'Shared assessment link missing.');
    sha=string(cicada_task_glm_sha256(link)); L=jsondecode(fileread(link));
    assert(sha==string(cicada_task_glm_sha256(link)),'Shared link changed while reading.');
    assert(strcmp(L.SchemaVersion,'shared_advisor_link_development_v0.1'));
    if isempty(L.Selection) || any(strcmp(L.Selection.Decision,{'assessment_only','not_used'}))
        text="A task-specific temporal-processing assessment was linked to Group processing; no advisor-informed selection was recorded.";
        return
    end
    S=L.Selection;
    assert(any(strcmp(S.Decision,{'accepted','alternative'})) && ...
        strcmp(S.AssessmentSHA256,L.AssessmentSHA256),'Invalid selection record.');
    assert(isfile(L.AssessmentPath) && strcmp(cicada_task_glm_sha256(L.AssessmentPath),L.AssessmentSHA256), ...
        'Assessment missing or changed.');
    A=jsondecode(fileread(L.AssessmentPath));
    assert(strcmp(cicada_task_glm_sha256(L.AssessmentPath),L.AssessmentSHA256),'Assessment changed during read.');
    assert(strcmp(A.SuggestedSetting,L.SuggestedSetting)&&strcmp(A.Status,'conditional_suggestion'));
    assert(isfield(Q.Provenance,'Runs') && ~isempty(Q.Provenance.Runs),'No processed runs.');
    runs=Q.Provenance.Runs; keys=strings(numel(runs),1);
    for k=1:numel(runs)
        r=runs(k);
        assert(strcmp(r.EffectiveProcessingPath,'matched_temporal_ica') && ...
            ~r.PreparationReusedFromCache && isfile(r.ProducerRecipeFile), ...
            'No fresh matched producer record for one or more runs.');
        F=jsondecode(fileread(r.ProducerRecipeFile));
        assert(strcmp(F.Schema,'cicada_group_preparation_recipe_v01') && ...
            strcmp(F.Assurance,'PRODUCER_TIME_HASH_LINK_NOT_NUMERICAL_RECONSTRUCTION') && ...
            isfield(F,'CompletedUTC') && isfield(F,'AdvisorSelectionLink'), ...
            'Producer record does not bind this decision.');
        e=F.AdvisorSelectionLink.Selection;
        assert(strcmp(e.path,link) && strcmp(e.sha256,sha),'Producer-time selection link differs.');
        assert(strcmp(F.Run.Subject,r.Subject) && strcmp(F.Run.Session,r.Session) && ...
            strcmp(F.Run.Task,r.Task) && strcmp(F.PreparedBOLD.GroupPreparedCleanedBOLD.path,r.GroupPreparedCleanedBOLD), ...
            'Producer run identity/output mismatch.');
        keys(k)="sub-"+string(r.Subject)+"/ses-"+string(r.Session)+"/"+string(r.Task);
        assert(F.RequestedProcessing.DetrendDegree==L.RequestedDegree && ...
            isequal(double(F.RequestedProcessing.RequestedFrequencyRangeHz(:)),double(L.RequestedFpassHz(:))), ...
            'Producer request differs from selection.');
        local_actual(F.ActualTemporal,L); local_actual(r.TemporalProcessing,L);
    end
    expected=string({L.VerifiedSubset.ScanKey});
    assert(numel(unique(keys))==numel(keys) && isequal(sort(keys(:)),sort(expected(:))), ...
        'Processed roster differs from the verified subset.');
    verified=true;
    intro="Temporal-processing parameters were selected with CICADA's task-specific advisor. Candidate polynomial detrending and temporal filters were evaluated for modeled task-response preservation and task-coefficient estimation error under hypothetical nuisance covariance models. Among compatible candidates within the specified near-optimal worst-case relative OLS error tolerance, the balanced suggestion maximized minimum modeled nuisance-energy suppression.";
    intro=intro+string(sprintf([' The assessment included %d acquisitions, %d candidate configurations and %d nuisance scenarios. ', ...
        'The preservation policy required at least %.4g%% of quadratic-reference energy, %.4g-%.4g%% incremental energy retention, ', ...
        'and at most %.4g%% incremental waveform distortion. The near-optimal error tolerance was %.4g%%.'], ...
        A.Execution.Acquisitions,numel(A.CandidateSummary),numel(A.ScenarioNames), ...
        A.Screen.MinEnergyVsQuadraticPct,A.Screen.MinIncrementalEnergyPct,A.Screen.MaxIncrementalEnergyPct, ...
        A.Screen.MaxIncrementalDistortionPct,A.NearTolerancePct));
    if strcmp(S.Decision,'accepted') && S.ExplicitlyAccepted && strcmp(S.SelectedSetting,L.SuggestedSetting)
        text=intro+" The researcher accepted the conditional balanced suggestion, which matched the recorded applied temporal processing.";
    elseif strcmp(S.Decision,'alternative')
        text=intro+" The researcher selected a different configuration from the conditional balanced suggestion; the applied temporal processing matched that selection.";
        if S.CandidateEvaluated && ~S.CandidateCompatible
            text=text+" The selected configuration was outside the advisor's prespecified preservation policy.";
        elseif ~S.CandidateEvaluated
            text=text+" The selected custom configuration was not evaluated in the advisor candidate grid.";
        end
    else
        error('Inconsistent explicit decision.');
    end
    if isfield(S,'ResearcherRationale') && strlength(string(S.ResearcherRationale))>0
        text=text+" Researcher-recorded rationale: "+string(S.ResearcherRationale);
    end
    warningText="Confirm advisor model specifications, thresholds, cohort scope and citations for publication; the conditional assessment does not establish statistical calibration.";
catch ME
    verified=false; text="";
    warningText="Advisor-informed application not verified: "+string(ME.message);
end
end
function local_actual(t,L)
assert(t.detrend_degree==L.RequestedDegree && strcmp(t.operation_order,'detrend_then_filter'),'Actual detrending differs.');
if L.RequestedDegree>0
    assert(t.detrended && strcmp(t.detrend_policy,'polynomial'),'Requested polynomial not applied.');
else
    assert(strcmp(t.detrend_policy,'mean_only'),'Mean removal not verified.');
end
f=double(L.RequestedFpassHz(:).');
if isempty(f)
    assert(~t.filtered && strcmp(t.filter_mode,'none'),'Unexpected filtering.');
else
    % Refuse skipped or changed filtering. Nyquist upper endpoint is the
    % high-pass convention, not an additional active low-pass cutoff.
    assert(numel(f)==2 && f(1)>=0 && f(2)>f(1) && t.filtered,'Requested filter not applied.');
    eff=[f(1) min(f(2),double(t.nyquist_hz))];
    mode="bandpass";
    if eff(1)==0, mode="lowpass"; elseif eff(2)==t.nyquist_hz, mode="highpass"; end
    assert(strcmp(t.filter_mode,mode) && max(abs(double(t.effective_fpass_hz(:).')-eff))<1e-9 && ...
        strcmpi(t.filter_family,'Butterworth') && t.prototype_order==2 && strcmp(t.zero_phase_method,'filtfilt'), ...
        'Actual filter differs from selected processing.');
end
end
