function test_cicada_qc_full_export_v0_5()
% Full one-entrypoint synthetic smoke test, including report and no-overwrite.
base=tempname;
root=fullfile(base,'cicada');
scan=fullfile(root,'sub-001','ses-01','rest');
cleaned=fullfile(scan,'cleaned');
mkdir(cleaned);
cleanup=onCleanup(@() rmdir(base,'s')); %#ok<NASGU>
writeText(fullfile(scan,'confounds_timeseries.tsv'),sprintf([ ...
    'framewise_displacement\tdvars\tstd_dvars\trmsd\n', ...
    'n/a\tn/a\tn/a\tn/a\n', ...
    '0.1\t5\t1\t0.01\n', ...
    '0.4\t8\t1.3\t0.04\n']));
p=struct('ProvenanceSchemaVersion','1.0', ...
    'Pipeline',struct('Stage','AutoCICADA', ...
       'Git',struct('Commit','TEST123','Dirty',false)), ...
    'ICSelection',struct('SignalICs',[1 3], 'NoiseICs',[2 4]));
writeText(fullfile(cleaned, ...
    'sub-001_ses-01_task-rest_CICADA_auto_nonagg_bold.json'), ...
    [jsonencode(p),sprintf('\n')]);
mkdir(fullfile(scan,'ic_auto_selection'));
writeText(fullfile(scan,'ic_auto_selection','compare_auto_cleaning.csv'), ...
    sprintf(['Row,Before,After\n','BOLDfreq,0.3,0.7\n', ...
        'FD_Corr,0.15,0.04\n']));
O=fullfile(base,'portable_export');
cfg=struct('cicada_root',root,'output_dir',O, ...
    'fd_thresholds',[0.2 0.5],'dry_run',true);
r=cicada_qc_full_export_v0_5(cfg);
assert(r.scan_count==1 && ~isfolder(O));
cfg.dry_run=false;
r=cicada_qc_full_export_v0_5(cfg);
assert(r.scan_count==1 && r.source_count==1 && r.qc_count==1);
assert(r.stage_summary_count==1 && r.report.scans==1);
assert(r.report.pending==1 && r.report.stage_summaries==1);
assert(isfile(fullfile(O,'qc_snapshot_v0_5','qc_report.html')));
assert(isfile(fullfile(O,'qc_snapshot_v0_5','scan_review_overview.tsv')));
rejected=false;
try,cicada_qc_full_export_v0_5(cfg);catch,rejected=true;end
assert(rejected,'Existing export must not be overwritten.');
fprintf('MATLAB v0.5 integrated portable QC export smoke test passed.\n');
end
function writeText(p,s)
[fid,msg]=fopen(p,'wt');assert(fid>0,msg);
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',s);
end
