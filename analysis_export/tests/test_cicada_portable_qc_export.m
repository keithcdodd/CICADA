function test_cicada_portable_qc_export()
% Synthetic integration test: base scan/FD, stage comparison, Group lineage.
base = tempname; root=fullfile(base,'cicada');
scan=fullfile(root,'sub-001','ses-01','rest');
cleaned=fullfile(scan,'cleaned');
mkdir(cleaned);
cleanup=onCleanup(@() rmdir(base,'s')); %#ok<NASGU>
fid=fopen(fullfile(scan,'confounds_timeseries.tsv'),'wt');assert(fid>0);
fprintf(fid,'framewise_displacement\tdvars\tstd_dvars\trmsd\n');
fprintf(fid,'n/a\tn/a\tn/a\tn/a\n0.1\t5\t1\t0.01\n0.4\t8\t1.3\t0.04\n');
fclose(fid);
p=struct('ProvenanceSchemaVersion','1.0', ...
    'Pipeline',struct('Stage','AutoCICADA','Git',struct('Dirty',false)), ...
    'ICSelection',struct('SignalICs',[1 3],'NoiseICs',[2 4]));
fid=fopen(fullfile(cleaned, ...
    'sub-001_ses-01_task-rest_CICADA_auto_nonagg_bold.json'),'wt');
assert(fid>0);fprintf(fid,'%s\n',jsonencode(p));fclose(fid);
mkdir(fullfile(scan,'ic_auto_selection'));
fid=fopen(fullfile(scan,'ic_auto_selection','compare_auto_cleaning.csv'),'wt');
assert(fid>0);
fprintf(fid,'Row,Percent_Change,Original\nGM,12,0.4\nFD_Corr,-18,0.2\n');
fclose(fid);

% A Group run whose source is Auto and selected flag matches its QC table.
groupRoot=fullfile(base,'cicada_group_qc');
gdir=fullfile(groupRoot,'rest','example_group');mkdir(gdir);
run=struct('Subject','001','Session','01','Task','rest', ...
    'SubjectLevelCleanedBOLD',fullfile(cleaned, ...
        'sub-001_ses-01_task-rest_CICADA_auto_nonagg_bold.nii.gz'), ...
    'SelectedForGroupICA',false,'EffectiveProcessingPath','matched');
g=struct('Pipeline',struct('Stage','GroupCICADA'), 'Runs',run);
fid=fopen(fullfile(gdir,'group_qc_provenance.json'),'wt');assert(fid>0);
fprintf(fid,'%s\n',jsonencode(g));fclose(fid);
fid=fopen(fullfile(gdir,'group_qc_table.csv'),'wt');assert(fid>0);
fprintf(fid, ['subject,session,task,image_keep,cicada_outliers,' ...
    'poorly_improved,improvement_screen_failed\n']);
fprintf(fid,'001,01,rest,false,true,true,false\n');fclose(fid);

out=fullfile(base,'export');
cfg=struct('cicada_root',root,'group_root',groupRoot, ...
    'output_dir',out,'dry_run',true);
a=cicada_portable_qc_export(cfg);
assert(a.scan_count==1 && ~isfolder(out));
cfg.dry_run=false;
a=cicada_portable_qc_export(cfg);
assert(a.scan_count==1 && a.source_count==1 && a.qc_count==1);
assert(a.stage_qc_metric_count==4 && a.group_run_count==1);
assert(isfile(fullfile(out,'stage_comparison_metrics.tsv')));
assert(isfile(fullfile(out,'group_qc_runs.tsv')));
T=readtable(fullfile(out,'group_qc_runs.tsv'),'FileType','text', ...
    'Delimiter',sprintf('\t'),'TextType','string');
assert(height(T)==1);
assert(T.scan_key(1)=="sub-001/ses-01/rest");
assert(string(T.selected_for_group_ica(1))=="false" || ...
       string(T.selected_for_group_ica(1))=="0");
assert(ismember('selection_agrees',T.Properties.VariableNames));
% Source protection and repeat export protection.
rejected=false;
try,cicada_portable_qc_export(cfg);catch,rejected=true;end
assert(rejected,'Expected refusal to overwrite an existing export.');
cfg.output_dir=fullfile(groupRoot,'bad');
rejected=false;
try,cicada_portable_qc_export(cfg);catch,rejected=true;end
assert(rejected,'Expected Group source-root protection.');
fprintf('MATLAB v0.3 detailed QC and Group index smoke test passed.\n');
end
