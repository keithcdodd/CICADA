function result = cicada_qc_detail_export(cfg)
% Additive MATLAB reader for CICADA comparison metrics and Group QC records.
% Input: cfg.cicada_root, cfg.output_dir (already contains scan_manifest.tsv),
% optional cfg.group_root. Never modifies source files or Group outcomes.
if nargin ~= 1 || ~isstruct(cfg) || ~isfield(cfg,'cicada_root') || ...
        ~isfield(cfg,'output_dir')
    error('CICADA:Export:Config','Need cfg.cicada_root and cfg.output_dir.');
end
root = char(java.io.File(char(cfg.cicada_root)).getCanonicalPath());
out = char(java.io.File(char(cfg.output_dir)).getCanonicalPath());
if ~isfile(fullfile(out,'scan_manifest.tsv'))
    error('CICADA:Export:Config','Run the base exporter first.');
end
stageOut = fullfile(out,'stage_comparison_metrics.tsv');
groupOut = fullfile(out,'group_qc_runs.tsv');
if isfile(stageOut) || isfile(groupOut)
    error('CICADA:Export:Safety','Refusing to overwrite existing detailed TSVs.');
end
% The base exporter has already checked this location; check independently.
if strcmp(root,out) || startsWith(out,[root filesep])
    error('CICADA:Export:Safety','Output within CICADA source tree.');
end
scanT = readtable(fullfile(out,'scan_manifest.tsv'), ...
    'FileType','text','Delimiter',sprintf('\t'),'TextType','string');
if ~ismember('scan_key',scanT.Properties.VariableNames)
    error('CICADA:Export:Schema','Missing scan_key in scan manifest.');
end
stageRows = cell(0,6);
for i = 1:height(scanT)
    key = char(scanT.scan_key(i));
    scanDir = fullfile(root, strrep(key,'/',filesep));
    types = {'auto','manual'};
    for k = 1:2
        stage = types{k};
        p = fullfile(scanDir, ['ic_' stage '_selection'], ...
            ['compare_' stage '_cleaning.csv']);
        if ~isfile(p), continue; end
        try
            T = readtable(p,'ReadRowNames',true);
            measures = T.Properties.VariableNames;
            metrics = T.Properties.RowNames;
            for r = 1:height(T)
                for c = 1:numel(measures)
                    x = T{r,c};
                    if iscell(x), x=x{1}; end
                    stageRows(end+1,:) = {key,stage,metrics{r}, ...
                        measures{c},scalarText(x), relpath(p,root)}; %#ok<AGROW>
                end
            end
        catch ME
            warning('CICADA:Export:CompareRead', ...
                'Could not parse %s (%s). No metrics exported for it.', p,ME.message);
        end
    end
end
% Group provenance is authoritative for processed runs; Group QC table is
% checked by key, not assumed aligned solely by row position.
groupRows = cell(0,14);
groupRoot = '';
if isfield(cfg,'group_root') && ~isempty(cfg.group_root)
    groupRoot = char(java.io.File(char(cfg.group_root)).getCanonicalPath());
end
if ~isempty(groupRoot) && isfolder(groupRoot)
    groupTasks = dir(groupRoot);
    for i = 1:numel(groupTasks)
        if ~groupTasks(i).isdir || startsWith(groupTasks(i).name,'.'),continue;end
        taskFolder=fullfile(groupRoot,groupTasks(i).name);
        groups=dir(taskFolder);
        for j=1:numel(groups)
            if ~groups(j).isdir || startsWith(groups(j).name,'.'),continue;end
            gdir=fullfile(taskFolder,groups(j).name);
            prov=fullfile(gdir,'group_qc_provenance.json');
            if ~isfile(prov), continue; end
            qc=fullfile(gdir,'group_qc_table.csv');
            groupId = [groupTasks(i).name '/' groups(j).name];
            try
                p=jsondecode(fileread(prov));
                runs = maybe(p,'Runs',struct([]));
                if ~isstruct(runs)
                    warning('CICADA:Export:Group','Invalid Runs in %s.',prov);
                    continue
                end
                if isfile(qc)
                    opts=detectImportOptions(qc);
                    idVars=intersect({'subject','session','task'}, ...
                        opts.VariableNames,'stable');
                    if ~isempty(idVars),opts=setvartype(opts,idVars,'string');end
                    q=readtable(qc,opts);
                else
                    q=table();
                end
                for r=1:numel(runs)
                    rr=runs(r);
                    sub=char(string(maybe(rr,'Subject','')));
                    ses=char(string(maybe(rr,'Session','')));
                    task=char(string(maybe(rr,'Task','')));
                    if isempty(sub) || isempty(task),continue;end
                    scanKey=['sub-' sub];
                    if ~isempty(ses),scanKey=[scanKey '/ses-' ses];end %#ok<AGROW>
                    scanKey=[scanKey '/' task]; %#ok<AGROW>
                    selected=scalarText(maybe(rr,'SelectedForGroupICA',''));
                    source=char(string(maybe(rr,'SubjectLevelCleanedBOLD','')));
                    sourceStage='';
                    if contains(source,'_CICADA_auto_'),sourceStage='auto';end
                    if contains(source,'_CICADA_manual_'),sourceStage='manual';end
                    matches=[];
                    if all(ismember({'subject','session','task'},q.Properties.VariableNames))
                        matches=find(string(q.subject)==string(sub) & ...
                            string(q.session)==string(ses) & string(q.task)==string(task));
                    end
                    tableKeep='';outlier='';poor='';improvement='';agrees='';
                    issue='';
                    if ~isfile(qc),issue='missing_group_qc_table';end
                    if isfile(qc) && isempty(matches),issue='no_matching_qc_row';end
                    if numel(matches)>1,issue='multiple_matching_qc_rows';end
                    if numel(matches)==1
                        idx=matches(1);
                        tableKeep=tableText(q,'image_keep',idx);
                        outlier=tableText(q,'cicada_outliers',idx);
                        poor=tableText(q,'poorly_improved',idx);
                        improvement=tableText(q,'improvement_screen_failed',idx);
                        if ~isempty(tableKeep) && ~isempty(selected)
                            agrees=lower(string(tableKeep))==lower(string(selected));
                            if ~agrees,issue='group_selection_disagreement';end
                        end
                    end
                    groupRows(end+1,:) = {groupId,scanKey,sourceStage,selected, ...
                        tableKeep,scalarText(agrees),outlier,poor,improvement, ...
                        numel(matches),relpath(prov,groupRoot), ...
                        conditionalRelpath(qc,groupRoot), ...
                        scalarText(maybe(rr,'EffectiveProcessingPath','')),issue}; %#ok<AGROW>
                end
            catch ME
                warning('CICADA:Export:GroupRead','Could not read Group %s: %s',gdir,ME.message);
            end
        end
    end
end
writeTable(stageOut,{'scan_key','stage','metric','measure','value','source_file'},stageRows);
writeTable(groupOut,{'group_id','scan_key','source_stage','selected_for_group_ica', ...
    'qc_table_image_keep','selection_agrees','cicada_outlier', ...
    'selected_stage_poorly_improved','improvement_screen_failed', ...
    'matching_qc_rows','group_provenance_file','group_qc_table_file', ...
    'effective_processing_path','warning'},groupRows);
result = struct('stage_qc_metric_count',size(stageRows,1), ...
    'group_run_count',size(groupRows,1));
fprintf('Detailed QC: %d stage-metric values and %d Group runs indexed.\n', ...
    result.stage_qc_metric_count,result.group_run_count);
end

function v = maybe(s,f,default)
if isstruct(s) && isfield(s,f),v=s.(f);else,v=default;end
end
function s=tableText(t,name,r)
s='';
if ismember(name,t.Properties.VariableNames)
    x=t{r,name};
    if iscell(x),x=x{1};end
    s=scalarText(x);
end
end
function s=scalarText(x)
if islogical(x) && isscalar(x)
    if x,s='true';else,s='false';end
elseif isnumeric(x) && isscalar(x)
    if isnan(x),s='';else,s=num2str(x,'%.15g');end
elseif ischar(x)
    s=x;
elseif isstring(x) && isscalar(x)
    if ismissing(x),s='';else,s=char(x);end
else
    s='';
end
s=strrep(strrep(strrep(s,sprintf('\t'),' '),sprintf('\r'),' '),sprintf('\n'),' ');
end
function s=relpath(p,root)
if ~startsWith(p,[root filesep])
    error('CICADA:Export:Path','File outside expected root: %s',p);
end
s=strrep(p(numel(root)+2:end),filesep,'/');
end
function s=conditionalRelpath(p,root)
if isfile(p),s=relpath(p,root);else,s='';end
end
function writeTable(path,head,rows)
if isfile(path),error('CICADA:Export:Safety','Refusing overwrite: %s',path);end
[fid,msg]=fopen(path,'wt');
if fid<0,error('CICADA:Export:Write','%s',msg);end
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(head,sprintf('\t')));
for i=1:size(rows,1)
    line=cell(1,numel(head));
    for j=1:numel(head),line{j}=scalarText(rows{i,j});end
    fprintf(fid,'%s\n',strjoin(line,sprintf('\t')));
end
end
