function result = cicada_qc_postprocess_v0_4(export_dir)
% CICADA_QC_POSTPROCESS_V0_4 Summarize an EXISTING v0.3 QC export.
% MATLAB only. No raw BOLD, fMRIPrep, CICADA, Group or FSL access.
% Adds (without overwriting):
%   stage_qc_summary.tsv       1 row/acquisition/Auto-or-Manual stage
%   ic_review_log_template.tsv 1 blank review decision row/acquisition
%
% Usage:
%   result = cicada_qc_postprocess_v0_4( ...
%       fullfile(getenv('HOME'),'Downloads','CICADA_QC_export_v0_3_...'));
%
% This is a standalone development add-on, not release CICADA code.
if nargin ~= 1 || ~(ischar(export_dir) || ...
        (isstring(export_dir) && isscalar(export_dir)))
    error('CICADA:Postprocess:Config','Provide one existing export directory.');
end
export_dir = char(export_dir);
if ~isfolder(export_dir)
    error('CICADA:Postprocess:Input','Export directory not found: %s',export_dir);
end
req = {'scan_manifest.tsv','source_manifest.tsv', ...
       'stage_comparison_metrics.tsv'};
for k=1:numel(req)
    if ~isfile(fullfile(export_dir,req{k}))
        error('CICADA:Postprocess:Input','Missing %s.',req{k});
    end
end
stage_path = fullfile(export_dir,'stage_qc_summary.tsv');
review_path = fullfile(export_dir,'ic_review_log_template.tsv');
if isfile(stage_path) || isfile(review_path)
    error('CICADA:Postprocess:Safety', ...
        'Refusing to overwrite an existing v0.4 output.');
end

scans = readtable(fullfile(export_dir,'scan_manifest.tsv'), ...
    'FileType','text','Delimiter',sprintf('\t'),'TextType','string');
sources = readtable(fullfile(export_dir,'source_manifest.tsv'), ...
    'FileType','text','Delimiter',sprintf('\t'),'TextType','string');
metrics = readtable(fullfile(export_dir,'stage_comparison_metrics.tsv'), ...
    'FileType','text','Delimiter',sprintf('\t'),'TextType','string');
checkColumns(scans, {'scan_key'},'scan_manifest');
checkColumns(sources, {'scan_key','stage'},'source_manifest');
checkColumns(metrics, {'scan_key','stage','metric','measure','value'}, ...
    'stage_comparison_metrics');

% CICADA-specific summary metrics (not study-condition-dependent).
% Full arbitrary metric vocabulary remains in stage_comparison_metrics.tsv.
metric_names = {'GM','GMWM','BOLDfreq','Highfreq','FD_Corr', ...
    'DVARS_Corr','best_power_overlap_norm','Smoothing_Retention'};
heads = {'scan_key','stage','provenance_present','cleaned_bold_exists', ...
    'signal_ic_n','noise_ic_n','git_commit','git_dirty', ...
    'comparison_value_count','duplicate_comparison_cells_n'};
for k=1:numel(metric_names)
    heads{end+1} = [metric_names{k} '_before']; %#ok<AGROW>
    heads{end+1} = [metric_names{k} '_after']; %#ok<AGROW>
end

% Include both stages when indicated by either the comparison or provenance.
all_keys = [string(sources.scan_key) + "|" + string(sources.stage); ...
            string(metrics.scan_key) + "|" + string(metrics.stage)];
all_keys = unique(all_keys,'stable');
rows = cell(0,numel(heads));
duplicate_groups = 0;
for k=1:numel(all_keys)
    tok = split(all_keys(k),'|');
    if numel(tok)~=2,continue;end
    key = tok(1); stage = tok(2);
    if ~(stage=="auto" || stage=="manual"), continue;end
    sm = string(sources.scan_key)==key & string(sources.stage)==stage;
    mm = string(metrics.scan_key)==key & string(metrics.stage)==stage;
    P = sources(sm,:);
    M = metrics(mm,:);
    source_exists = height(P)>0;
    cleaned_exists = '';
    sig = ''; noi = ''; commit = ''; dirty = '';
    if height(P)==1
        cleaned_exists = fieldValue(P,'cleaned_bold_exists',1);
        sig = fieldValue(P,'signal_ic_n',1);
        noi = fieldValue(P,'noise_ic_n',1);
        commit = fieldValue(P,'git_commit',1);
        dirty = fieldValue(P,'git_dirty',1);
    end
    ndup=0;
    if ~isempty(M)
        cell_keys=string(M.metric)+"|"+string(M.measure);
        [~,~,groups]=unique(cell_keys);
        counts=accumarray(groups,1);
        ndup=sum(counts(counts>1)-1);
    end
    duplicate_groups=duplicate_groups+ndup;
    row={char(key),char(stage),source_exists,cleaned_exists, ...
        sig,noi,commit,dirty,height(M),ndup};
    for j=1:numel(metric_names)
        row{end+1}=metricValue(M,metric_names{j},'Before'); %#ok<AGROW>
        row{end+1}=metricValue(M,metric_names{j},'After'); %#ok<AGROW>
    end
    rows(end+1,:)=row; %#ok<AGROW>
end

review_heads = {'scan_key','review_status','final_source_stage', ...
    'manual_change_reason','reviewer_id','reviewed_on','notes'};
review_rows=cell(0,numel(review_heads));
for k=1:height(scans)
    review_rows(end+1,:) = {char(string(scans.scan_key(k))), ...
        'pending','','','','',''}; %#ok<AGROW>
end

% Write both tables only after input schema has been checked.
writeTSV(stage_path,heads,rows);
writeTSV(review_path,review_heads,review_rows);
result=struct('stage_count',size(rows,1), ...
    'review_rows',size(review_rows,1), ...
    'duplicate_comparison_cells_n',duplicate_groups, ...
    'stage_summary',stage_path,'review_template',review_path);
fprintf('v0.4 summary: %d acquisition-stage rows; %d review rows; %d duplicate metric cells.\n', ...
    result.stage_count,result.review_rows,result.duplicate_comparison_cells_n);
fprintf('Added stage_qc_summary.tsv and ic_review_log_template.tsv to %s\n',export_dir);
end

function checkColumns(T,expected,label)
if ~all(ismember(expected,T.Properties.VariableNames))
    error('CICADA:Postprocess:Schema', ...
        'Required columns missing in %s.',label);
end
end
function out=fieldValue(T,name,i)
out='';
if ismember(name,T.Properties.VariableNames)
    out=scalarText(T.(name)(i));
end
end
function x=metricValue(T,metric,measure)
x='';
if height(T)==0,return;end
idx=string(T.metric)==string(metric) & string(T.measure)==string(measure);
if sum(idx)==1
    j=find(idx,1);
    x=fieldValue(T,'value',j);
end
end
function s=scalarText(x)
if iscell(x)
    if isempty(x),s='';return;end
    x=x{1};
end
if islogical(x) && isscalar(x)
    if x,s='true';else,s='false';end
elseif isnumeric(x) && isscalar(x)
    if isnan(x),s='';else,s=num2str(x,'%.15g');end
elseif isstring(x) && isscalar(x)
    if ismissing(x),s='';else,s=char(x);end
elseif ischar(x)
    s=x;
else
    s='';
end
s=strrep(strrep(strrep(s,sprintf('\t'),' '),sprintf('\r'),' '),sprintf('\n'),' ');
end
function writeTSV(path,headers,rows)
if isfile(path),error('CICADA:Postprocess:Safety','Refusing overwrite: %s',path);end
[fid,msg]=fopen(path,'wt');
if fid<0,error('CICADA:Postprocess:Write','%s',msg);end
cleaner=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(headers,sprintf('\t')));
for i=1:size(rows,1)
    row=cell(1,numel(headers));
    for j=1:numel(headers),row{j}=scalarText(rows{i,j});end
    fprintf(fid,'%s\n',strjoin(row,sprintf('\t')));
end
end
