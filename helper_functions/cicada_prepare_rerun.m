function cicada_prepare_rerun(task_dir, mode, protected)
% Explicit wrapper reruns replace only documented, CICADA-managed outputs.
% Never remove the task directory, MELODIC, shared anatomy, or raw inputs.
% Auto invalidates dependent Manual results; archive lightweight IC decisions.
% Manual leaves the input checker and all Auto/shared results alone.
assert(ismember(mode, {'auto','manual'}), 'Unknown rerun mode.');
if nargin < 3, protected = {}; end
assert(ischar(task_dir) && ~isempty(task_dir), 'Invalid task directory.');
if ~isfolder(task_dir), return; end
root = canonical(task_dir);
[parent, task] = fileparts(root);
[parent, ses] = fileparts(parent);
[~, sub] = fileparts(parent);
assert(~isempty(sub) && ~isempty(ses) && ~isempty(task), ...
    'Expected subject/session/task directory structure.');
prefix = [sub '_' ses '_task-' task];
if strcmp(mode,'auto')
    dirs = {'ic_auto_selection','ic_manual_selection','regressors_timeseries','logs', ...
        'support_products/direct_data','support_products/ic_auto', ...
        'support_products/ic_manual'};
    tags = 'CICADA_(auto|manual)_nonagg|orig|6p|8p|9p|12p|16p|18p|24p|28p|30p|32p|36p';
    qctags = 'CICADA_(auto|manual)_nonagg';
    names = {'hrf_conditions.csv','hrf_conditions_raw.csv','Task_Condition_Info.mat', ...
        'funcmask_constrained.nii.gz','funcmask_constrained_provenance.tsv', ...
        'funcmask_CICADA_auto_signal_constrained.nii.gz', ...
        'funcmask_CICADA_manual_signal_constrained.nii.gz', ...
        'confounds_timeseries.tsv','confounds_timeseries.csv', ...
        'funcfile_preproc_bold.json','.CICADA_COMPLETE'};
    % Known temporary selection outputs left in the root by interrupted runs.
    for t = {'auto','manual'}
        ct=t{1};
        for suffix = {'noise_dist_ICs.csv','signal_dist_ICs.csv', ...
                'noise_dist_indices.csv','signal_dist_indices.csv', ...
                'noise_dist_covariates.csv','noise_dist_covariates.txt'}
            names{end+1} = [ct '_' suffix{1}]; %#ok<AGROW>
        end
        names = [names, {['IC_' ct '_checker.csv'], ...
            ['feature_' ct '_vals.csv'], ['feature_' ct '_norms.csv'], ...
            ['compare_' ct '_cleaning.csv']}]; %#ok<AGROW>
    end
    names = [names, {'DecisionVariables_Auto.mat','DecisionVariables_Manual.mat', ...
        'eval_manual_table.csv','changed_signal_label_manual_ICs.csv', ...
        'PotentialSignalICs.nii.gz','SignalICs.nii.gz','NoiseICs.nii.gz', ...
        'SignalICOverlap.nii.gz','NoiseICOverlap.nii.gz', ...
        'SignalandNoiseICOverlap.nii.gz','SignalICOverlap_prob_smoothed.nii.gz', ...
        'Max_NoiseIC_GM.nii.gz','Max_SignalIC_NotGM.nii.gz'}];
else
    dirs = {'support_products/ic_manual'};
    tags = 'CICADA_manual_nonagg';
    qctags = tags;
    names = {}; % Never remove a supplied Manual checker.
end
% Match only the canonical acquisition's generated BOLD and QC names.
filepat = ['^' regexptranslate('escape',prefix) '_(' tags ')_bold\.(nii\.gz|json)$'];
qcpat = ['^' regexptranslate('escape',prefix) '_(' qctags ')_vs_.+_(qc_vals\.mat|qc_plots\.jpg|significance\.csv)$'];
for folder = {'','cleaned','qc'}
    rel=folder{1};
    D=dir(fullfile(root,rel)); D=D(~[D.isdir]);
    for k=1:numel(D)
        pat=filepat; if strcmp(rel,'qc'), pat=qcpat; end
        if ~isempty(regexp(D(k).name,pat,'once'))
            names{end+1}=fullfile(rel,D(k).name); %#ok<AGROW>
        end
    end
end
% Preflight ALL deletion targets before making changes. Reject redirected
% paths and any overlap with supplied inputs. Do not follow directory links.
paths={}; kinds=[];
for k=1:numel(dirs)
    p=fullfile(root,dirs{k});
    if isfolder(p), paths{end+1}=p; kinds(end+1)=true; end %#ok<AGROW>
end
for k=1:numel(names)
    p=fullfile(root,names{k});
    if isfile(p), paths{end+1}=p; kinds(end+1)=false; end %#ok<AGROW>
end
for k=1:numel(paths)
    p=paths{k};
    assert(strcmp(canonical(p),p),'CICADA:RerunRedirectedPath', ...
        'Refusing redirected cleanup path: %s',p);
    if kinds(k)
        check_tree(p);
    end
    for j=1:numel(protected)
        v=protected{j};
        if ~(ischar(v)|| (isstring(v)&&isscalar(v))) || isempty(v), continue; end
        if ~isfile(v) && ~isfolder(v), continue; end
        q=canonical(char(v));
        assert(~strcmp(q,p) && ~startsWith(q,[p filesep]), ...
            'CICADA:RerunInputConflict','Cleanup would remove supplied input: %s',q);
    end
end
if strcmp(mode,'auto')
    draft=fullfile(root,'ic_auto_selection','IC_manual_checker.csv');
    final=fullfile(root,'ic_manual_selection','IC_manual_checker.csv');
    if isfile(draft)||isfile(final)
        hist=fullfile(root,'review_history');
        if ~isfolder(hist), mkdir(hist); end
        assert(strcmp(canonical(hist),hist),'Redirected review history directory.');
        dest=tempname(hist); [ok,msg]=mkdir(dest); assert(ok,'%s',msg);
        old={draft,final,fullfile(root,'ic_auto_selection','IC_auto_checker.csv'), ...
            fullfile(root,'cleaned',[prefix '_CICADA_auto_nonagg_bold.json']), ...
            fullfile(root,'cleaned',[prefix '_CICADA_manual_nonagg_bold.json'])};
        labels={'draft_manual_checker.csv','final_manual_checker.csv','original_auto_checker.csv', ...
            'old_auto_provenance.json','old_manual_provenance.json'};
        for k=1:numel(old)
            if isfile(old{k})
                [ok,msg]=copyfile(old{k},fullfile(dest,labels{k})); assert(ok,'%s',msg);
            end
        end
        fprintf('Archived previous IC decisions (not reusable labels): %s\n',dest);
    end
end
% Invalidate batch completion before deleting any generated products.
if strcmp(mode,'auto')
    marker=fullfile(root,'.CICADA_COMPLETE');
    if isfile(marker), delete(marker); end
end
for k=1:numel(paths)
    p=paths{k};
    if kinds(k)
        [ok,msg]=rmdir(p,'s'); assert(ok,'Cannot remove %s: %s',p,msg);
    elseif isfile(p)
        delete(p); assert(~isfile(p),'Cannot remove %s',p);
    end
end
if strcmp(mode,'auto')
    for d={'ic_auto_selection','regressors_timeseries'}
        p=fullfile(root,d{1});
        [ok,msg]=mkdir(p); assert(ok,'%s',msg);
    end
end
fprintf('Prepared %s rerun: %d managed paths invalidated.\n',mode,numel(paths));
end

function p=canonical(p)
f=java.io.File(char(p)); p=char(f.getCanonicalPath());
end

function check_tree(p)
D=dir(p); D=D(~ismember({D.name},{'.','..'}));
for k=1:numel(D)
    q=fullfile(p,D(k).name);
    assert(strcmp(canonical(q),q),'CICADA:RerunRedirectedPath', ...
        'Refusing redirected cleanup entry: %s',q);
    if D(k).isdir, check_tree(q); end
end
end
