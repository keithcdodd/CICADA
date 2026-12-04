function M = cicada_task_filter_models(X, TR, events, names, p, sampleTimes)
% Research prototype. X is the authoritative raw task design. Without
% verified events/timing, return canonical-only; do not invent HRF variants.
% Event mode supports the existing continuous double-gamma boxcar/impulse
% model, NOT parametric modulation, FIR, continuous regressors, custom HRFs.
validateattributes(X,{'numeric'},{'2d','real','finite','nonempty'});
validateattributes(TR,{'numeric'},{'scalar','real','finite','positive'});
X=double(X);
M=struct('Name',"canonical",'Tier',"canonical",'X',X, ...
    'Parameters',[],'NeuralModel',"supplied_design");
if nargin==2, return; end
assert(nargin==6,'Supply all event-model inputs or only X and TR.');
assert(istable(events) && all(ismember({'onset','duration','trial_type'}, ...
    events.Properties.VariableNames)),'Invalid events table.');
% Strict first prototype: no silent ignoring of additional model columns.
assert(all(ismember(events.Properties.VariableNames, ...
    {'onset','duration','trial_type'})), ...
    'Additional event columns: use canonical-only unless model is verified.');
names=strtrim(string(names)); names=names(:).';
assert(numel(names)==size(X,2) && numel(unique(names))==numel(names) ...
    && ~any(strcmpi(names,'baseline')) && all(strlength(names)>0), ...
    'Invalid condition names.');
p=double(p(:).'); t=double(sampleTimes(:)); N=size(X,1);
assert(numel(p)==7 && all(isfinite(p)) && all(p([1:5 7])>0) && p(6)>=0, ...
    'Expected causal double-gamma HRF parameters.');
assert(numel(t)==N && all(isfinite(t)) && ...
    max(abs(diff(t)-TR))<1e-8*max(1,TR),'Nonuniform or invalid sampling times.');
assert(all(isfinite(events.onset)) && all(isfinite(events.duration)) && ...
    all(events.duration>=0),'Invalid event timing.');
Xcheck=cicada_task_hrf_design(events,TR,N,names,p,t);
assert(max(abs(Xcheck(:)-X(:)))<=1e-8*max(1,max(abs(X(:)))), ...
    'Canonical reconstruction mismatch: do not generate alternatives.');
M.Parameters=p; M.NeuralModel="supplied_boxcar_impulse";
% A one-second shift of the positive gamma peak is literature-motivated
% sensitivity, not an empirically bounded population distribution. Unlike
% a negative onset shift it remains causal. The undershoot is held fixed.
for shift=[-1 1]
    q=p; q(1)=p(1)+shift;
    if q(1)<=q(3), continue; end
    M(end+1)=makeModel("peak_shift_"+string(shift),"hrf_sensitivity",q,events,"sustained"); %#ok<AGROW>
end
% Stress tests: whole-HRF scaling, not validated physiological bounds.
for scale=[.75 1.25]
    q=p; q([1 2 3 4 7])=scale*q([1 2 3 4 7]);
    M(end+1)=makeModel("hrf_scale_"+string(scale),"hrf_stress",q,events,"sustained"); %#ok<AGROW>
end
% Onset-dominant response is a neural-model stress test only. Preserve
% short events/impulses; skip identical models for event-only designs.
active=~strcmpi(strtrim(string(events.trial_type)),"baseline");
if any(events.duration(active)>2)
    E=events; E.duration(active)=min(E.duration(active),2);
    M(end+1)=makeModel("onset_2s","neural_stress",p,E,"onset_2s");
    q=p; q([1 2 3 4 7])=.75*q([1 2 3 4 7]);
    M(end+1)=makeModel("fast_onset_2s","neural_stress",q,E,"onset_2s");
end
    function m=makeModel(name,tier,q,E,neural)
        V=cicada_task_hrf_design(E,TR,N,names,q,t);
        m=struct('Name',name,'Tier',tier,'X',V,'Parameters',q,'NeuralModel',neural);
    end
end
