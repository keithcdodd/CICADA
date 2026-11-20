function result = cicada_qc_report_v0_5(cfg)
% CICADA_QC_REPORT_V0_5 Compact metadata-only QC/review snapshot.
% Standalone MATLAB-only companion. Does not open NIfTI, alter CICADA,
% select signal/noise ICs, modify review decisions, or imply exclusions.
%
% Required: cfg.export_dir -- EXISTING v0.3 + v0.4 export folder
%           cfg.output_dir -- NEW output folder outside cfg.export_dir
% Optional: cfg.review_log -- TSV review decision file (defaults to the
%           v0.4 ic_review_log_template.tsv in cfg.export_dir)
%
% Outputs in cfg.output_dir:
%   scan_review_overview.tsv  -- one acquisition/row, descriptive QC + review
%   qc_report.html           -- offline, self-contained metadata summary
%   snapshot_checks.tsv     -- objective presence/consistency diagnostics
%
% This is NOT CICADA's future image-based QC report. MATLAB execution must
% be validated locally before relying on it beyond this development test.
if nargin ~= 1 || ~isstruct(cfg) || ~isfield(cfg,'export_dir') || ...
        ~isfield(cfg,'output_dir')
    error('CICADA:QCReport:Config','Need cfg.export_dir and cfg.output_dir.');
end
root = canonicalPath(cfg.export_dir);
out = canonicalPath(cfg.output_dir);
if ~isfolder(root)
    error('CICADA:QCReport:Input','Export directory not found: %s',root);
end
if strcmp(root,out) || startsWith(root,[out filesep])
    error('CICADA:QCReport:Safety', ...
        'Output cannot equal or contain the input export directory.');
end
if isfolder(out) && ~isempty(nonDotEntries(out))
    error('CICADA:QCReport:Safety','Refusing nonempty output: %s',out);
end
required = {'scan_manifest.tsv','source_manifest.tsv', ...
    'scan_qc_summary.tsv','stage_comparison_metrics.tsv', ...
    'stage_qc_summary.tsv'};
for i = 1:numel(required)
    if ~isfile(fullfile(root,required{i}))
        error('CICADA:QCReport:Input','Missing %s in export.',required{i});
    end
end
scans = loadTSV(fullfile(root,'scan_manifest.tsv'));
sources = loadTSV(fullfile(root,'source_manifest.tsv'));
qc = loadTSV(fullfile(root,'scan_qc_summary.tsv'));
stages = loadTSV(fullfile(root,'stage_qc_summary.tsv'));
requireColumns(scans,{'scan_key'},'scan_manifest');
requireColumns(sources,{'scan_key','stage'},'source_manifest');
requireColumns(qc,{'scan_key'},'scan_qc_summary');
requireColumns(stages,{'scan_key','stage'},'stage_qc_summary');

reviewPath = fullfile(root,'ic_review_log_template.tsv');
if isfield(cfg,'review_log') && ~isempty(cfg.review_log)
    reviewPath = char(cfg.review_log);
end
reviews = table();
if isfile(reviewPath)
    reviews = loadTSV(reviewPath);
    requireColumns(reviews,{'scan_key','review_status','final_source_stage'}, ...
        'review log');
end
checkUnique(scans.scan_key,'scan_manifest scan_key');
checkUnique(qc.scan_key,'scan_qc_summary scan_key');
if height(reviews)>0,checkUnique(reviews.scan_key,'review scan_key');end
stageKeys = string(stages.scan_key) + '|' + string(stages.stage);
if numel(unique(stageKeys)) ~= numel(stageKeys)
    error('CICADA:QCReport:Schema','Duplicate acquisition-stage summary keys.');
end

headers = {'scan_key','sub','ses','task','run','n_volumes', ...
    'fd_valid_n','fd_mean_mm','fd_gt_0p2mm_n','fd_gt_0p5mm_n', ...
    'auto_provenance_n','manual_provenance_n','stage_summary_n', ...
    'review_status','final_source_stage','manual_change_reason', ...
    'reviewer_id','reviewed_on','review_notes','integrity_warnings'};
overview = cell(0,numel(headers));
checks = cell(0,3);
counts = struct('scans',height(scans),'confounds',height(qc), ...
    'stage_summaries',height(stages),'pending',0, ...
    'with_auto_provenance',0,'with_manual_provenance',0, ...
    'missing_stage',0,'git_dirty_stages',0, ...
    'reviewed',0,'group_runs',0);
for i = 1:height(scans)
    key = string(scans.scan_key(i));
    srcI = find(string(sources.scan_key)==key);
    qI = find(string(qc.scan_key)==key);
    sI = find(string(stages.scan_key)==key);
    if height(reviews)>0
        rI = find(string(reviews.scan_key)==key);
    else
        rI = [];
    end
    autoN = sum(strcmpi(string(sources.stage(srcI)),'auto'));
    manualN = sum(strcmpi(string(sources.stage(srcI)),'manual'));
    counts.with_auto_provenance=counts.with_auto_provenance+(autoN>0);
    counts.with_manual_provenance=counts.with_manual_provenance+(manualN>0);
    if isempty(sI),counts.missing_stage=counts.missing_stage+1;end
    reviewStatus = 'not_recorded'; finalStage = '';
    reason = ''; reviewer = ''; reviewedOn = ''; notes = '';
    if ~isempty(rI)
        reviewStatus = cellText(reviews,'review_status',rI);
        finalStage = lower(cellText(reviews,'final_source_stage',rI));
        reason = cellText(reviews,'manual_change_reason',rI);
        reviewer = cellText(reviews,'reviewer_id',rI);
        reviewedOn = cellText(reviews,'reviewed_on',rI);
        notes = cellText(reviews,'notes',rI);
    end
    if isempty(reviewStatus), reviewStatus='pending';end
    if strcmpi(reviewStatus,'pending') || strcmpi(reviewStatus,'not_recorded')
        counts.pending = counts.pending + 1;
    else
        counts.reviewed = counts.reviewed + 1;
    end
    issues = {};
    if isempty(qI),issues{end+1}='missing_confounds_summary';end %#ok<AGROW>
    if isempty(sI),issues{end+1}='no_stage_comparison_summary_yet';end %#ok<AGROW>
    if autoN>1 || manualN>1
        issues{end+1}='duplicate_stage_provenance'; %#ok<AGROW>
    end
    for j = 1:numel(srcI)
        if isTrue(cellText(sources,'git_dirty',srcI(j)))
            counts.git_dirty_stages=counts.git_dirty_stages+1;
        end
        if isFalse(cellText(sources,'cleaned_bold_exists',srcI(j)))
            issues{end+1}='stage_provenance_but_cleaned_image_missing'; %#ok<AGROW>
        end
    end
    if ~isempty(finalStage) && ~ismember(finalStage,{'auto','manual'})
        issues{end+1}='invalid_final_stage_value'; %#ok<AGROW>
    end
    if strcmp(finalStage,'manual') && manualN==0
        issues{end+1}='manual_selected_without_manual_provenance'; %#ok<AGROW>
    end
    if strcmp(finalStage,'auto') && autoN==0
        issues{end+1}='auto_selected_without_auto_provenance'; %#ok<AGROW>
    end
    if ~isempty(rI) && ~isempty(finalStage) && strcmpi(reviewStatus,'pending')
        issues{end+1}='pending_review_has_selected_stage'; %#ok<AGROW>
    end
    if ~isempty(qI) && numel(qI)>1
        issues{end+1}='duplicate_confounds_summary'; %#ok<AGROW>
    end
    if ~isempty(issues)
        for j=1:numel(issues)
            checks(end+1,:)={char(key),issues{j},'check_or_document'}; %#ok<AGROW>
        end
    end
    overview(end+1,:) = {char(key),cellText(scans,'sub',i), ...
        cellText(scans,'ses',i),cellText(scans,'task',i), ...
        cellText(scans,'run',i), ...
        firstOrBlank(qc,'n_volumes',qI), ...
        firstOrBlank(qc,'fd_valid_n',qI), ...
        firstOrBlank(qc,'fd_mean_mm',qI), ...
        firstOrBlank(qc,'fd_gt_0p2mm_n',qI), ...
        firstOrBlank(qc,'fd_gt_0p5mm_n',qI), ...
        autoN,manualN,numel(sI),reviewStatus,finalStage,reason, ...
        reviewer,reviewedOn,notes,strjoin(unique(issues,'stable'),';')}; %#ok<AGROW>
end

% Stage summary integrity: catch source/metric orphan rows, preserving raw
% comparison tables and never inventing a selected stage.
for i=1:height(stages)
    key = string(stages.scan_key(i)); st = string(stages.stage(i));
    if ~any(string(scans.scan_key)==key)
        checks(end+1,:)={char(key),'stage_summary_missing_from_scan_manifest', ...
            char(st)}; %#ok<AGROW>
    end
    if ~any(string(sources.scan_key)==key & string(sources.stage)==st)
        checks(end+1,:)={char(key),'comparison_without_stage_provenance', ...
            char(st)}; %#ok<AGROW>
    end
    if str2double(cellText(stages,'duplicate_comparison_cells_n',i))>0
        checks(end+1,:)={char(key),'duplicate_comparison_metric_cells', ...
            char(st)}; %#ok<AGROW>
    end
end
for i=1:height(reviews)
    if ~any(string(scans.scan_key)==string(reviews.scan_key(i)))
        checks(end+1,:)={cellText(reviews,'scan_key',i), ...
            'review_row_not_in_current_scan_snapshot','retain_and_reconcile'}; %#ok<AGROW>
    end
end

% Group source is optional and may be empty before GroupCICADA finishes.
group = table();
groupPath = fullfile(root,'group_qc_runs.tsv');
if isfile(groupPath)
    group = loadTSV(groupPath);
    counts.group_runs=height(group);
end

% Render all output text in memory before writing. MATLAB HTML is an
% overview of existing metadata, not a replacement for IC spatial review.
html = makeHTML(counts,overview,headers,stages,group,checks);
if ~isfolder(out)
    [ok,msg]=mkdir(out);
    if ~ok,error('CICADA:QCReport:Write','%s',msg);end
end
writeTSV(fullfile(out,'scan_review_overview.tsv'),headers,overview);
writeTSV(fullfile(out,'snapshot_checks.tsv'), ...
    {'scan_key','check','detail'},checks);
writeText(fullfile(out,'qc_report.html'),html);
result = counts;
result.integrity_check_n=size(checks,1);
result.output_dir=out;
result.review_log_used='';
if isfile(reviewPath),result.review_log_used=reviewPath;end
fprintf(['QC v0.5: %d acquisitions, %d stage summaries, %d pending/unrecorded ', ...
    'reviews, %d descriptive checks, %d Group rows.\n'], ...
    counts.scans,counts.stage_summaries,counts.pending,size(checks,1), ...
    counts.group_runs);
fprintf('Wrote read-only-source QC report to %s\n',out);
end

function html=makeHTML(counts,overview,heads,stages,group,checks)
css = ['body{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif;', ...
    'color:#172536;background:#f6f8fa;margin:0;padding:28px;}', ...
    'main{max-width:1200px;margin:auto;}h1{font-size:26px;margin-bottom:5px;}', ...
    'h2{font-size:19px;margin-top:30px;}p{line-height:1.5;}', ...
    '.muted{color:#536273}.card{background:white;border:1px solid #dce3e9;', ...
    'border-radius:10px;padding:16px;margin-top:16px;overflow-x:auto;}', ...
    'table{border-collapse:collapse;width:100%;font-size:13px;}', ...
    'td,th{border-bottom:1px solid #e1e6eb;padding:9px;', ...
    'vertical-align:top;text-align:left;white-space:nowrap;}', ...
    'th{background:#eef3f7;color:#263c4e;position:sticky;top:0;}', ...
    '.number{font-variant-numeric:tabular-nums;}.small{font-size:12px;}', ...
    '.foot{padding:10px 0 30px}.tablewrap{overflow-x:auto;}'];
html = ['<!doctype html><html lang="en"><head><meta charset="utf-8">', ...
    '<meta name="viewport" content="width=device-width,initial-scale=1">', ...
    '<title>CICADA QC metadata snapshot</title><style>',css, ...
    '</style></head><body><main><h1>CICADA QC metadata snapshot</h1>', ...
    '<p class="muted">Generated from existing portable CICADA metadata and copied confounds. ', ...
    'No automatic IC, scan, ROI, or Group exclusion decisions are made here.</p>'];
html=[html,'<section class="card"><h2>Acquisition inventory</h2><p class="number">', ...
    num2str(counts.scans),' acquisitions &nbsp; | &nbsp; ', ...
    num2str(counts.confounds),' confounds summaries &nbsp; | &nbsp; ', ...
    num2str(counts.stage_summaries),' Auto/Manual stage summaries &nbsp; | &nbsp; ', ...
    num2str(counts.pending),' pending/unrecorded reviews &nbsp; | &nbsp; ', ...
    num2str(counts.group_runs),' Group records</p>', ...
    '<p class="small muted">Git dirty provenance records: ', ...
    num2str(counts.git_dirty_stages), ...
    '. A dirty flag is a provenance detail, not evidence of denoising failure.</p>', ...
    '<div class="tablewrap">',htmlCellTable(heads,overview, ...
    {'scan_key','n_volumes','fd_mean_mm','fd_gt_0p2mm_n', ...
    'auto_provenance_n','manual_provenance_n','review_status', ...
    'final_source_stage','integrity_warnings'}),'</div></section>'];

sh = {'scan_key','stage','signal_ic_n','noise_ic_n', ...
    'BOLDfreq_before','BOLDfreq_after','Highfreq_before', ...
    'Highfreq_after','FD_Corr_before','FD_Corr_after', ...
    'best_power_overlap_norm_before','best_power_overlap_norm_after'};
html=[html,'<section class="card"><h2>Existing Auto/Manual comparison metrics</h2>', ...
    '<p class="small muted">Values are descriptive. No significance, ', ...
    'fixed accept/reject cutoffs or automatic superiority claims.</p>', ...
    '<div class="tablewrap">',htmlTable(stages,sh),'</div></section>'];
if height(group)>0
    gh={'group_id','scan_key','source_stage','selected_for_group_ica', ...
        'qc_table_image_keep','selection_agrees','cicada_outlier', ...
        'improvement_screen_failed','warning'};
    html=[html,'<section class="card"><h2>Group source decisions</h2>', ...
        '<p class="small muted">Group ICA image selection is not universal ', ...
        'scientific eligibility.</p>',htmlTable(group,gh),'</section>'];
end
html=[html,'<section class="card"><h2>Presence and consistency checks</h2>', ...
    '<p class="small muted">These report missing or inconsistent records; ', ...
    'they are not scan-quality judgments.</p>', ...
    htmlCellTable({'scan_key','check','detail'},checks, ...
       {'scan_key','check','detail'}),'</section>', ...
    '<p class="small muted foot">This is an offline metadata overview, ', ...
    'not CICADA image-based spatial/temporal IC QC, not an fMRIPrep report, ', ...
    'and not calibrated statistical inference. Keep the TSVs and source ', ...
    'provenance for independent audit.</p></main></body></html>'];
end

function out=htmlTable(T,names)
if height(T)==0
    out='<p class="muted">No records available.</p>';return;
end
present=names(ismember(names,T.Properties.VariableNames));
if isempty(present)
    out='<p class="muted">No displayable columns available.</p>';return;
end
rows=cell(height(T),numel(present));
for i=1:height(T)
    for j=1:numel(present)
        rows{i,j}=cellText(T,present{j},i);
    end
end
out=htmlCellTable(present,rows,present);
end
function out=htmlCellTable(heads,rows,names)
idx=zeros(1,numel(names));
for j=1:numel(names),idx(j)=find(strcmp(heads,names{j}),1);end
out='<table><thead><tr>';
for j=1:numel(names),out=[out,'<th>',htmlEsc(names{j}),'</th>'];end %#ok<AGROW>
out=[out,'</tr></thead><tbody>'];
for i=1:size(rows,1)
    out=[out,'<tr>']; %#ok<AGROW>
    for j=1:numel(names)
        x=textCell(rows{i,idx(j)});
        if isempty(x),x='—';end %#ok<AGROW>
        out=[out,'<td>',htmlEsc(x),'</td>']; %#ok<AGROW>
    end
    out=[out,'</tr>']; %#ok<AGROW>
end
out=[out,'</tbody></table>'];
end
function out=htmlEsc(s)
out=textCell(s);
out=strrep(out,'&','&amp;');
out=strrep(out,'<','&lt;');
out=strrep(out,'>','&gt;');
out=strrep(out,'"','&quot;');
out=strrep(out,'''','&#39;');
end
function x=firstOrBlank(T,name,indices)
x='';
if numel(indices)==1,x=cellText(T,name,indices);end
end
function x=cellText(T,name,i)
x='';
if isempty(i) || ~ismember(name,T.Properties.VariableNames)
    return
end
v=T.(name)(i);
if iscell(v),v=v{1};end
x=textCell(v);
end
function x=textCell(v)
if ischar(v),x=v;
elseif isstring(v) && isscalar(v)
    if ismissing(v),x='';else,x=char(v);end
elseif islogical(v) && isscalar(v)
    if v,x='true';else,x='false';end
elseif isnumeric(v) && isscalar(v)
    if isnan(v),x='';else,x=num2str(v,'%.15g');end
else,x='';end
x=strrep(strrep(strrep(x,sprintf('\t'),' '), ...
    sprintf('\r'),' '),sprintf('\n'),' ');
end
function v=isTrue(x)
v=ismember(lower(strtrim(x)),{'true','1','yes'});
end
function v=isFalse(x)
v=ismember(lower(strtrim(x)),{'false','0','no'});
end
function checkUnique(x,label)
x=string(x);
if numel(unique(x))~=numel(x)
    error('CICADA:QCReport:Schema','Duplicate %s.',label);
end
end
function requireColumns(T,names,label)
if ~all(ismember(names,T.Properties.VariableNames))
    error('CICADA:QCReport:Schema','Missing columns in %s.',label);
end
end
function T=loadTSV(path)
% Keep all exported fields as text. In particular, do not turn sub-001
% or ses-01 into numeric 1 and lose leading zeros on import.
opts=detectImportOptions(path,'FileType','text', ...
    'Delimiter',sprintf('\t'));
opts=setvartype(opts,opts.VariableNames,'string');
T=readtable(path,opts);
end
function p=canonicalPath(p)
if ~usejava('jvm')
    error('CICADA:QCReport:Java','MATLAB bundled JVM required for safe path check.');
end
p=char(java.io.File(char(p)).getCanonicalPath());
end
function entries=nonDotEntries(p)
entries=dir(p);entries=entries(~ismember({entries.name},{'.','..'}));
end
function writeTSV(path,headers,rows)
if isfile(path),error('CICADA:QCReport:Safety','Refusing overwrite %s',path);end
[fid,msg]=fopen(path,'wt');
if fid<0,error('CICADA:QCReport:Write','%s',msg);end
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(headers,sprintf('\t')));
for i=1:size(rows,1)
    values=cell(1,numel(headers));
    for j=1:numel(headers)
        values{j}=textCell(rows{i,j});
    end
    fprintf(fid,'%s\n',strjoin(values,sprintf('\t')));
end
end
function writeText(path,s)
if isfile(path),error('CICADA:QCReport:Safety','Refusing overwrite %s',path);end
[fid,msg]=fopen(path,'wt');
if fid<0,error('CICADA:QCReport:Write','%s',msg);end
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',s);
end
