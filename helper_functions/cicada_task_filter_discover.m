function R = cicada_task_filter_discover(roster)
% DEVELOPMENT: read-only scan-design discovery, not a BIDS validator.
% roster: table of ScanKey (sub-X/ses-Y/task), ScanDir, EventsFile.
% EventsFile is resolved by the caller using the same intended Group roster.
% Never infer a server-to-Mac path by basename alone; reconstruction must
% match saved raw HRF, and event-file association is explicitly recorded.
% Only documented timing and exactly reconstructed supported event models
% are considered ready for a joint recommendation in this initial gate.
assert(istable(roster) && height(roster)>0 && all(ismember( ...
    {'ScanKey','ScanDir','EventsFile'},roster.Properties.VariableNames)));
keys=string(roster.ScanKey); dirs=string(roster.ScanDir); events=string(roster.EventsFile);
assert(all(~ismissing(keys) & strlength(keys)>0) && numel(unique(keys))==height(roster));
status=strings(height(roster),1); message=status; designHash=status; eventHash=status; jsonHash=status;
A=struct('Key',{},'TR',{},'Models',{});
cache=containers.Map('KeyType','char','ValueType','any');
for k=1:height(roster)
    try
        parts=split(keys(k),'/');
        assert(numel(parts)==3 && startsWith(parts(1),'sub-') && startsWith(parts(2),'ses-'), ...
            'Expected full subject/session/task key.');
        if strcmpi(parts(3),'rest') && (ismissing(events(k)) || strlength(events(k))==0)
            status(k)="rest_skip"; continue
        end
        assert(isfolder(dirs(k)),'Scan directory missing.');
        Xfile=fullfile(dirs(k),'hrf_conditions_raw.csv');
        Jfile=fullfile(dirs(k),'cleaned',parts(1)+"_"+parts(2)+"_task-"+parts(3)+"_CICADA_auto_nonagg_bold.json");
        assert(isfile(Xfile) && isfile(Jfile),'Raw HRF or exact Auto sidecar missing.');
        J=jsondecode(fileread(Jfile));
        assert(isfield(J,'TaskHRF') && isfield(J,'RepetitionTime'),'Task HRF provenance missing.');
        h=J.TaskHRF;
        assert(strcmp(h.name,'double_gamma_continuous_v1') && ...
            strcmp(h.normalization,'unit_continuous_HRF_area'),'Unsupported saved HRF recipe.');
        H=readtable(Xfile,'VariableNamingRule','preserve'); X=table2array(H);
        assert(isnumeric(X) && all(isfinite(X(:))) && ~isempty(X),'Invalid raw task design.');
        TR=double(J.RepetitionTime); validateattributes(TR,{'double'},{'scalar','positive','finite'});
        assert(h.timing_details.ReferenceVerifiedFromMetadata==true && ...
            h.timing_details.NumberOfVolumes==size(X,1) && ...
            abs(h.timing_details.TRSeconds-TR)<1e-10,'Timing reference missing or inconsistent.');
        assert(~ismissing(events(k)) && isfile(events(k)),'Explicit resolved events file required.');
        [~,a,b]=fileparts(h.events_file); [~,c,d]=fileparts(events(k));
        assert(strcmp([char(a) char(b)],[char(c) char(d)]),'Events filename differs from producer record.');
        cacheKey=char(events(k));
        if isKey(cache,cacheKey)
            ev=cache(cacheKey);
        else
            ev.Hash=string(cicada_task_glm_sha256(events(k)));
            ev.Table=readtable(events(k),'FileType','text','Delimiter','\t','TextType','string');
            assert(ev.Hash==string(cicada_task_glm_sha256(events(k))),'Events changed during read.');
            cache(cacheKey)=ev;
        end
        E=ev.Table;
        M=cicada_task_filter_models(X,TR,E,string(H.Properties.VariableNames), ...
            h.parameters,h.sample_times_seconds);
        assert(any(string({M.Tier})=="hrf_sensitivity"),'HRF sensitivity unavailable.');
        designHash(k)=string(cicada_task_glm_sha256(Xfile));
        eventHash(k)=ev.Hash;
        jsonHash(k)=string(cicada_task_glm_sha256(Jfile));
        A(end+1)=struct('Key',keys(k),'TR',TR,'Models',M); %#ok<AGROW>
        status(k)="ready";
        message(k)="Canonical reconstruction verified; event clock alignment still requires scientific verification.";
    catch ME
        status(k)="blocked"; message(k)=string(ME.message);
    end
end
R=struct(); R.Acquisitions=A;
R.Coverage=table(keys,dirs,events,status,message,designHash,eventHash,jsonHash, ...
    'VariableNames',{'ScanKey','ScanDir','EventsFile','Status','Message','RawDesignSHA256','EventsSHA256','AutoSidecarSHA256'});
R.AllReady=all(status=="ready");
R.RestOnly=all(status=="rest_skip");
% Do not produce a misleading subgroup suggestion after dropping failures.
R.CanAssess=R.AllReady && ~isempty(A);
end
