function S = cicada_task_filter_selection(assessmentFile, decision, setting, rationale, custom)
% DEVELOPMENT: make an explicit, hash-linked decision record. No writes,
% no application, no claim of producer verification. The caller must
% subsequently bind this record to the actual Group roster and recipe.
% decision: accepted | alternative | not_used | assessment_only
% setting: evaluated Setting ID, or "custom" for out-of-grid choices.
% custom: struct with Degree and FpassHz when setting="custom" only.
if nargin<3, setting=""; end
if nargin<4, rationale=""; end
if nargin<5, custom=[]; end
assessmentFile=string(assessmentFile); decision=string(decision);
setting=string(setting); rationale=string(rationale);
assert(isscalar(assessmentFile)&&isscalar(decision)&&isscalar(setting)&&isscalar(rationale)&& ...
    ~any(ismissing([assessmentFile decision setting rationale])));
assert(ismember(decision,["accepted","alternative","not_used","assessment_only"]),'Invalid decision.');
hash=cicada_task_glm_sha256(assessmentFile);
A=jsondecode(fileread(assessmentFile));
assert(strcmp(hash,cicada_task_glm_sha256(assessmentFile)),'Assessment changed while reading.');
assert(strcmp(A.Version,'cohort_preflight_development_v0.3'),'Unsupported assessment schema.');
assert(isfield(A,'Status')&&isfield(A,'SuggestedSetting'),'Incomplete assessment.');
suggested=string(A.SuggestedSetting); assert(isscalar(suggested));
S=struct('SchemaVersion',"selection_development_v0.1", ...
    'AssessmentPath',assessmentFile,'AssessmentSHA256',string(hash), ...
    'AssessmentStatus',string(A.Status),'SuggestedSetting',suggested, ...
    'Decision',decision,'SelectedSetting',setting,'ResearcherRationale',rationale, ...
    'ExplicitlyAccepted',false,'CandidateEvaluated',false,'CandidateCompatible',[], ...
    'CandidateNearOptimal',[],'Candidate',[],'CustomRequest',[], ...
    'RecordedAtUTC',string(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
    'AppliedVerified',false,'Note',"Decision only; no processing performed. Requires roster and producer-recipe binding before Methods attribution.");
if decision=="assessment_only"
    assert(strlength(setting)==0&&isempty(custom),'Assessment-only does not record a selection.');
    return
end
assert(strlength(setting)>0,'Explicit selection requires a setting.');
if decision=="accepted"
    assert(strcmp(A.Status,'conditional_suggestion')&&strlength(suggested)>0&&setting==suggested, ...
        'Acceptance must match an available suggestion.');
elseif decision=="alternative"
    assert(strcmp(A.Status,'conditional_suggestion')&&strlength(suggested)>0&&setting~=suggested, ...
        'Alternative must differ from an available suggestion.');
end
if setting=="custom"
    assert(decision~="accepted"&&isstruct(custom)&&isscalar(custom)&& ...
        isfield(custom,'Degree')&&isfield(custom,'FpassHz'),'Custom choice requires Degree and FpassHz.');
    p=custom.Degree; f=custom.FpassHz;
    assert(isa(p,'double')&&isreal(p)&&isscalar(p)&&isfinite(p)&&p>=0&&p==fix(p),'Invalid polynomial degree.');
    assert(isa(f,'double')&&isreal(f)&&(isempty(f)||(numel(f)==2&&all(isfinite(f(:)))&&f(1)>=0&&f(2)>f(1))),'Invalid requested frequency range.');
    S.CustomRequest=struct('Degree',p,'FpassHz',reshape(f,1,[]));
    S.Note="Custom request, not identified as an evaluated candidate; no compatibility claim. No processing performed.";
else
    assert(isempty(custom),'Custom parameters only allowed for a custom request.');
    assert(isfield(A,'CandidateSummary')&&isstruct(A.CandidateSummary),'No evaluated candidate table.');
    C=A.CandidateSummary; idx=find(string({C.Setting})==setting); assert(isscalar(idx),'Unknown or duplicate candidate.');
    q=C(idx); assert(q.AllValid,'Selected candidate was not valid across the assessed designs.');
    S.CandidateEvaluated=true; S.CandidateCompatible=logical(q.Compatible);
    S.CandidateNearOptimal=logical(q.NearOptimal); S.Candidate=q;
    if decision=="accepted"
        assert(q.IsSuggested&&q.Compatible&&q.NearOptimal,'Inconsistent suggestion record.');
        S.ExplicitlyAccepted=true;
    end
end
end
