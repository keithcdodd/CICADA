function R=cicada_task_temporal_advisor(cfg)
% CICADA_TASK_TEMPORAL_ADVISOR: metadata/design-only temporal advice.
% cfg.Roster: existing CICADA acquisition table (ScanKey, ScanDir,
% EventsFile, Selected), OR cfg.Acquisitions: explicit standalone structs.
% Standalone fields: Key, TR, N, EventsFile (BIDS TSV) and either
% SampleTimesSeconds (scalar phase or N-vector) or PreprocBoldJSON;
% optional HRFParameters and Conditions. Alternatively X (raw task-only
% design, N rows) gives canonical-only diagnostics, no balanced suggestion.
% cfg.OutputDir optional NEW directory; cfg.Detail optional true/false.
% No images read or modified; no FSL required. Signal Processing Toolbox.
assert(isstruct(cfg)&&isscalar(cfg),'Expected configuration struct.');
out=""; if isfield(cfg,'OutputDir'), out=string(cfg.OutputDir); end
assert(isscalar(out)&&~ismissing(out));
detail=true; if isfield(cfg,'Detail'), detail=cfg.Detail; end
assert(islogical(detail)&&isscalar(detail));
assert(xor(isfield(cfg,'Roster'),isfield(cfg,'Acquisitions')),'Specify Roster or Acquisitions, not both.');
if isfield(cfg,'Roster')
    R=cicada_task_filter_cohort_preflight(cfg.Roster,"",false);
else
    S=cfg.Acquisitions; assert(isstruct(S)&&~isempty(S)&&all(isfield(S,{'Key','TR','N'})));
    keys=string({S.Key}).'; assert(all(strlength(keys)>0&~ismissing(keys))&&numel(unique(keys))==numel(keys));
    A=struct('Key',{},'TR',{},'Models',{}); status=repmat("blocked",numel(S),1); msg=strings(numel(S),1);
    provenance=cell(numel(S),1);
    for i=1:numel(S)
        try
            q=S(i); tr=double(q.TR); n=double(q.N);
            validateattributes(tr,{'double'},{'scalar','finite','positive'});
            validateattributes(n,{'double'},{'scalar','integer','>=',16});
            if isfield(q,'X')&&~isempty(q.X)
                assert(size(q.X,1)==n,'Design length mismatch.');
                M=cicada_task_filter_models(q.X,tr);
                provenance{i}=struct('InputType',"supplied_raw_design",'Design',q.X,'TR',tr,'N',n);
                msg(i)="Canonical-only design; no HRF sensitivity or automatic suggestion.";
            else
                assert(isfield(q,'EventsFile')&&isfile(q.EventsFile),'EventsFile missing.');
                eventHash=string(cicada_task_glm_sha256(q.EventsFile));
                E=readtable(q.EventsFile,'FileType','text','Delimiter','\t','TextType','string');
                assert(eventHash==string(cicada_task_glm_sha256(q.EventsFile)),'Events changed during read.');
                assert(all(ismember(E.Properties.VariableNames,{'onset','duration','trial_type'})), ...
                    'Extra event columns are not silently ignored; supply an explicit design instead.');
                names=unique(strtrim(string(E.trial_type)),'stable'); names=names(~strcmpi(names,'baseline'));
                if isfield(q,'Conditions')&&~isempty(q.Conditions), names=string(q.Conditions); end
                p=[6 16 1 1 6 0 32]; if isfield(q,'HRFParameters')&&~isempty(q.HRFParameters), p=double(q.HRFParameters); end
                opts=struct();
                if isfield(q,'SampleTimesSeconds')&&~isempty(q.SampleTimesSeconds), opts.TaskSamplingReference=q.SampleTimesSeconds;
                elseif isfield(q,'PreprocBoldJSON')&&strlength(string(q.PreprocBoldJSON))>0, opts.PreprocBoldJSON=q.PreprocBoldJSON;
                else, error('Supply processed BOLD timing metadata or an explicit sampling reference.'); end
                [t,info]=cicada_resolve_task_timing(tr,n,opts);
                assert(info.ReferenceVerifiedFromMetadata||isfield(opts,'TaskSamplingReference'),'Processed time reference not established.');
                X=cicada_task_hrf_design(E,tr,n,names,p,t);
                M=cicada_task_filter_models(X,tr,E,names,p,t);
                provenance{i}=struct('InputType',"event_design",'EventsFile',string(q.EventsFile), ...
                    'EventsSHA256',eventHash,'Timing',info,'SampleTimesSeconds',t, ...
                    'Conditions',names,'HRFParameters',p,'Design',X);
                msg(i)="Conditional on supplied event clock and sampling reference; not independently verified.";
            end
            A(end+1)=struct('Key',keys(i),'TR',tr,'Models',M); status(i)="ready"; %#ok<AGROW>
        catch ME
            msg(i)=string(ME.message);
        end
    end
    C=table(keys,status,msg,'VariableNames',{'ScanKey','Status','Message'});
    R=struct('Version',"cohort_preflight_development_v0.3",'Coverage',C,'Status',"blocked", ...
        'SuggestedSetting',"",'Assessment',[],'Execution',[],'StandaloneInputs',{provenance}, ...
        'Note',"Standalone design assessment. No settings applied; timing and nuisance assumptions require scientific review.");
    if all(status=="ready")
        [U,~,counts]=cicada_task_filter_unique_designs(A); R.Assessment=cicada_task_filter_joint_stream(U,counts);
        R.Execution=R.Assessment.Execution; R.SuggestedSetting=R.Assessment.SuggestedSetting;
        R.Status="assessed_no_suggestion"; if strlength(R.SuggestedSetting)>0, R.Status="conditional_suggestion"; end
    end
end
R.Profiles=table();
if ~isempty(R.Assessment)&&any(R.Assessment.Summary.AllValid)
    D=cicada_task_filter_frontier(R.Assessment); R.Profiles=cicada_task_filter_profiles(D);
end
% Write report via shared helper (tables converted explicitly inside writer).
if strlength(out)>0, cicada_task_filter_write_report(R,out,detail); end
end
