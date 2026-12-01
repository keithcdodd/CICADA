function C = cicada_group_review_attention_v01(cfg)
% CICADA_GROUP_REVIEW_ATTENTION_V01  Descriptive, headless scan QC shortlist.
% Saves a CSV of CURRENT automatic CICADA outliers and/or points beyond
% ordinary Tukey 1.5*IQR boxplot whiskers in the eight review dimensions.
% The whisker-only designation NEVER changes image_keep, classifications,
% review decisions, or analysis eligibility. No graphics or review log.
assert(isstruct(cfg) && isscalar(cfg) && isfield(cfg,'GroupDir') && ...
    ~isempty(cfg.GroupDir),'GroupDir is required.');
G=char(string(cfg.GroupDir));
p=fullfile(G,'group_qc.mat');
assert(isfile(p),'Saved Group QC result missing.');
S=load(p,'Group_QC');
assert(isfield(S,'Group_QC') && isfield(S.Group_QC,'final_qc_table') ...
    && istable(S.Group_QC.final_qc_table),'Invalid Group QC table.');
T=S.Group_QC.final_qc_table;
req={'subject','session','task','cicada_outliers'};
assert(all(ismember(req,T.Properties.VariableNames)),'Missing scan keys/flags.');
n=height(T);
keys="sub-"+regexprep(strip(string(T.subject)),'^sub-','')+ ...
    "/ses-"+regexprep(strip(string(T.session)),'^ses-','')+ ...
    "/"+strip(string(T.task));
assert(n>0 && all(~ismissing(keys) & strlength(keys)>0) && ...
    numel(unique(keys))==n,'Invalid/duplicate scan identifiers.');
flags=local_bool(T.cicada_outliers,'cicada_outliers');
manual=false(n,1);
if ismember('manually_adjusted',T.Properties.VariableNames)
    manual=local_bool(T.manually_adjusted,'manually_adjusted');
end
reasons=repmat("",n,1);
if ismember('outlier_reasons',T.Properties.VariableNames)
    reasons=string(T.outlier_reasons(:));
    reasons(ismissing(reasons))="";
else
    fields={'high_retained_motion','low_gm_jaccard', ...
        'low_GM_NotGM_mean_var_prop','low_power_overlap', ...
        'low_boldfreq_highfreq_ratio','low_ics_labeled_signal', ...
        'improvement_screen_failed'};
    for j=1:numel(fields)
        f=fields{j};
        if ismember(f,T.Properties.VariableNames)
            v=local_bool(T.(f),f);
        elseif isfield(S.Group_QC,f)
            v=local_bool(S.Group_QC.(f),f);
        else
            continue
        end
        assert(numel(v)==n,'Invalid flag length: %s',f);
        for i=find(v).'
            if strlength(reasons(i))>0,reasons(i)=reasons(i)+" | ";end
            reasons(i)=reasons(i)+string(f);
        end
    end
end
reasons(flags & strlength(reasons)==0)="reason_unavailable_in_saved_qc";

% These values are the eight REVIEW displays, not eight new exclusion rules.
reviewMetrics={'FD_GM_mean_abs_corr','DVARS_GM_mean_abs_corr', ...
    'boldfreq_highfreq_ratio','Spikiness','Smoothing_Retention', ...
    'gm_signal_jaccard','fraction_signal_variance_kept', ...
    'denoising_success_score'};
whiskerCount=zeros(n,1);
whiskerDetails=repmat("",n,1);
for j=1:numel(reviewMetrics)
    f=reviewMetrics{j};
    if ~ismember(f,T.Properties.VariableNames),continue;end
    vals=T.(f);
    if ~isnumeric(vals) || ~isvector(vals) || numel(vals)~=n,continue;end
    vals=double(vals(:)); valid=isfinite(vals);
    if nnz(valid)<4,continue;end
    quartiles=prctile(vals(valid),[25 75]);
    iqrValue=quartiles(2)-quartiles(1);
    if ~isfinite(iqrValue) || iqrValue<=0,continue;end
    low=valid & vals<quartiles(1)-1.5*iqrValue;
    high=valid & vals>quartiles(2)+1.5*iqrValue;
    whiskerCount=whiskerCount+double(low)+double(high);
    for i=find(low).'
        if strlength(whiskerDetails(i))>0
            whiskerDetails(i)=whiskerDetails(i)+" | ";
        end
        whiskerDetails(i)=whiskerDetails(i)+string(f)+" (low)";
    end
    for i=find(high).'
        if strlength(whiskerDetails(i))>0
            whiskerDetails(i)=whiskerDetails(i)+" | ";
        end
        whiskerDetails(i)=whiskerDetails(i)+string(f)+" (high)";
    end
end
attention=flags | whiskerCount>0;
category=repmat("descriptive_whisker_only",nnz(attention),1);
category(flags(attention))="automatic_CICADA_outlier";
C=table(keys(attention),category,flags(attention),manual(attention), ...
    reasons(attention),whiskerCount(attention),whiskerDetails(attention), ...
    'VariableNames',{'scan_key','review_category','cicada_outliers', ...
    'manually_adjusted','automatic_outlier_reasons', ...
    'outside_whisker_metric_count','outside_whisker_metrics'});
% Publish atomically; dashboard opening remains completely read-only.
out=fullfile(G,'CICADA_group_review_attention.csv');
tmp=[tempname(G),'.csv'];
cleaner=onCleanup(@()local_remove(tmp)); %#ok<NASGU>
writetable(C,tmp);
[ok,msg]=movefile(tmp,out,'f');
assert(ok,'Could not save descriptive review CSV: %s',msg);
end

function x=local_bool(v,name)
if islogical(v)
    x=v(:);
elseif isnumeric(v)
    assert(all(isfinite(v(:)) & ismember(v(:),[0 1])), ...
        'Invalid binary %s.',name);
    x=logical(v(:));
else
    s=lower(strip(string(v(:))));
    assert(all(ismember(s,["true","false","0","1"])), ...
        'Invalid binary %s.',name);
    x=s=="true" | s=="1";
end
end

function local_remove(p)
if isfile(p),delete(p);end
end
