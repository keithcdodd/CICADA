function L=cicada_task_filter_shared_link(T,opts,degree,fpass)
% Verify selected Group scans against a frozen shared assessment (possibly
% multiple runs). Small metadata hashes only. Requested settings are not
% attestation of what the producer actually applied.
f=string(opts.SharedAssessment); assert(isscalar(f)&&isfile(f));
sha=string(cicada_task_glm_sha256(f)); J=jsondecode(fileread(f));
assert(strcmp(J.Version,'cohort_preflight_development_v0.3')&&strcmp(J.Status,'conditional_suggestion'));
assert(isfield(J,'Coverage')&&isstruct(J.Coverage));
D=cicada_task_filter_discover(T(T.Selected,:)); assert(D.CanAssess,'Current selected designs not all ready.');
C=J.Coverage; assert(numel(unique(string({C.ScanKey})))==numel(C),'Duplicate shared keys.');
for i=1:height(D.Coverage)
    q=D.Coverage(i,:); ix=find(string({C.ScanKey})==q.ScanKey);
    assert(isscalar(ix)&&C(ix).Selected&&strcmp(C(ix).Status,'ready'),'Selected scan absent or excluded in shared assessment: %s',q.ScanKey);
    for name=["RawDesignSHA256","EventsSHA256","AutoSidecarSHA256"]
        assert(string(C(ix).(name))==q.(name),'Shared assessment stale for %s (%s).',q.ScanKey,name);
    end
end
assert(sha==string(cicada_task_glm_sha256(f)),'Assessment changed during verification.');
L=struct('SchemaVersion',"shared_advisor_link_development_v0.1",'AssessmentPath',f,'AssessmentSHA256',sha, ...
    'VerifiedSubset',table2struct(D.Coverage),'SuggestedSetting',string(J.SuggestedSetting), ...
    'RequestedDegree',degree,'RequestedFpassHz',fpass,'Selection',[], ...
    'AppliedVerified',false,'Note',"Current design metadata verified against shared assessment. Actual producer settings not yet attested.");
if isfield(opts,'Decision')
    decision=string(opts.Decision); setting=""; rationale=""; custom=[];
    if isfield(opts,'Setting'), setting=string(opts.Setting); end
    if isfield(opts,'Rationale'), rationale=string(opts.Rationale); end
    if isfield(opts,'Custom'), custom=opts.Custom; end
    S=cicada_task_filter_selection(f,decision,setting,rationale,custom);
    assert(string(S.AssessmentSHA256)==sha,'Selection and shared assessment differ.');
    if decision~="assessment_only"
        if S.CandidateEvaluated
            q=S.Candidate; assert(degree==q.Degree,'Requested degree differs from selection.');
            switch string(q.Mode)
                case "none", assert(isempty(fpass),'Selected no additional filter.');
                case {"lowpass","bandpass"}, assert(isequal(double(fpass(:).'),[q.LowHz q.HighHz]),'Requested filter differs from selection.');
                case "highpass", assert(numel(fpass)==2&&fpass(1)==q.LowHz&&all(fpass(2)>=1./(2*[D.Acquisitions.TR])),'Requested filter differs from high-pass selection.');
                otherwise, error('Unknown selected filter mode.');
            end
        else
            assert(degree==S.CustomRequest.Degree&&isequal(fpass(:).',S.CustomRequest.FpassHz),'Requested settings differ from custom decision.');
        end
    end
    L.Selection=S;
end
end
