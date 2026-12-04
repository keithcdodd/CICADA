function R=cicada_task_filter_cohort_preflight(T,outDir,discoveryOnly)
% DEVELOPMENT: read-only inputs; outputs only to a new explicit directory.
% Never run Group processing or choose settings on behalf of researcher.
if nargin<3, discoveryOnly=false; end
if nargin<2, outDir=""; end
assert(istable(T) && height(T)>0 && all(ismember({'ScanKey','ScanDir','EventsFile','Selected'},T.Properties.VariableNames)));
assert(islogical(T.Selected) && iscolumn(T.Selected) && any(T.Selected));
assert(numel(unique(string(T.ScanKey)))==height(T));
assert(islogical(discoveryOnly)&&isscalar(discoveryOnly));
D=cicada_task_filter_discover(T(T.Selected,:));
C=T(:,{'ScanKey','ScanDir','EventsFile','Selected'}); n=height(T);
C.Status=repmat("user_excluded",n,1); C.Message=repmat("Explicit Group pre-exclusion; not evaluated.",n,1);
C.RawDesignSHA256=strings(n,1); C.EventsSHA256=strings(n,1); C.AutoSidecarSHA256=strings(n,1);
C.RepresentativeKey=strings(n,1); C.DesignMultiplicity=zeros(n,1);
fields={'Status','Message','RawDesignSHA256','EventsSHA256','AutoSidecarSHA256'};
for k=1:numel(fields), C.(fields{k})(T.Selected)=D.Coverage.(fields{k}); end
R=struct('Version',"cohort_preflight_development_v0.3",'Coverage',C, ...
    'Status',"blocked",'SuggestedSetting',"",'Assessment',[], ...
    'Execution',[],'Note',"Conditional on saved task model and event clock alignment; no settings applied. Not an acquisition eligibility or inference decision.");
if D.RestOnly
    R.Status="rest_skip";
elseif D.CanAssess
    [U,map,counts]=cicada_task_filter_unique_designs(D.Acquisitions);
    ix=find(T.Selected); repKeys=string({U.Key});
    R.Coverage.RepresentativeKey(ix)=reshape(repKeys(map),[],1);
    R.Coverage.DesignMultiplicity(ix)=counts(map);
    R.Execution=struct('SelectedAcquisitions',numel(ix),'UniqueDesigns',numel(U), ...
        'UniqueGeometries',size(unique([reshape([U.TR],[],1),reshape(arrayfun(@(a)size(a.Models(1).X,1),U),[],1)],'rows'),1));
    if discoveryOnly
        R.Status="discovery_only";
    else
        R.Assessment=cicada_task_filter_joint_stream(U,counts);
        R.SuggestedSetting=R.Assessment.SuggestedSetting;
        R.Execution=R.Assessment.Execution;
        R.Status="assessed_no_suggestion";
        if strlength(R.SuggestedSetting)>0, R.Status="conditional_suggestion"; end
    end
end
if strlength(string(outDir))>0, cicada_task_filter_write_report(R,outDir,true); end
end
