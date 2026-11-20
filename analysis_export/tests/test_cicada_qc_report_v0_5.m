function test_cicada_qc_report_v0_5()
% Metadata-only synthetic integration and safety test.
base=tempname;
mkdir(base);
cleanup=onCleanup(@() rmdir(base,'s')); %#ok<NASGU>
E=fullfile(base,'v03_v04_export');mkdir(E);
writeText(fullfile(E,'scan_manifest.tsv'),sprintf([ ...
    'scan_key\tsub\tses\ttask\trun\n', ...
    'sub-001/ses-01/rest\t001\t01\trest\t\n', ...
    'sub-002/ses-02/foodpics_run-02\t002\t02\tfoodpics\t02\n']));
writeText(fullfile(E,'source_manifest.tsv'),sprintf([ ...
    'scan_key\tstage\tcleaned_bold_exists\tgit_dirty\n', ...
    'sub-001/ses-01/rest\tauto\ttrue\ttrue\n']));
writeText(fullfile(E,'scan_qc_summary.tsv'),sprintf([ ...
    'scan_key\tn_volumes\tfd_valid_n\tfd_mean_mm\tfd_gt_0p2mm_n\tfd_gt_0p5mm_n\n', ...
    'sub-001/ses-01/rest\t300\t299\t0.25\t120\t18\n', ...
    'sub-002/ses-02/foodpics_run-02\t172\t171\t0.30\t80\t15\n']));
writeText(fullfile(E,'stage_comparison_metrics.tsv'),sprintf([ ...
    'scan_key\tstage\tmetric\tmeasure\tvalue\tsource_file\n', ...
    'sub-001/ses-01/rest\tauto\tBOLDfreq\tAfter\t0.70\tcompare.csv\n']));
writeText(fullfile(E,'stage_qc_summary.tsv'),sprintf([ ...
    'scan_key\tstage\tprovenance_present\tcleaned_bold_exists', ...
    '\tsignal_ic_n\tnoise_ic_n\tBOLDfreq_before\tBOLDfreq_after', ...
    '\tHighfreq_before\tHighfreq_after\tFD_Corr_before', ...
    '\tFD_Corr_after\tbest_power_overlap_norm_before', ...
    '\tbest_power_overlap_norm_after\tduplicate_comparison_cells_n\n', ...
    'sub-001/ses-01/rest\tauto\ttrue\ttrue\t10\t50', ...
    '\t0.30\t0.70\t0.50\t0.10\t0.12\t0.04\t0.20\t0.55\t0\n']));
rev=fullfile(E,'ic_review_log_template.tsv');
writeText(rev,sprintf([ ...
    'scan_key\treview_status\tfinal_source_stage', ...
    '\tmanual_change_reason\treviewer_id\treviewed_on\tnotes\n', ...
    'sub-001/ses-01/rest\treviewed_auto_accepted\tauto', ...
    '\t\treviewer1\t2026-11-18\taccepted\n', ...
    'sub-002/ses-02/foodpics_run-02\tpending\t\t\t\t\t\n']));
sourceLog=fileread(rev);
O=fullfile(base,'report');
cfg=struct('export_dir',E,'output_dir',O);
r=cicada_qc_report_v0_5(cfg);
assert(r.scans==2 && r.confounds==2 && r.stage_summaries==1);
assert(r.pending==1 && r.reviewed==1 && r.git_dirty_stages==1);
assert(r.missing_stage==1 && r.group_runs==0);
assert(r.integrity_check_n==1);
assert(strcmp(sourceLog,fileread(rev)),'Original review log was changed.');
assert(isfile(fullfile(O,'qc_report.html')));
assert(isfile(fullfile(O,'snapshot_checks.tsv')));
dataPath=fullfile(O,'scan_review_overview.tsv');
opts=detectImportOptions(dataPath,'FileType','text', ...
    'Delimiter',sprintf('\t'));
opts=setvartype(opts,opts.VariableNames,'string');
T=readtable(dataPath,opts);
assert(height(T)==2);
assert(string(T.scan_key(1))=="sub-001/ses-01/rest");
assert(string(T.sub(1))=="001",'Leading zero in participant ID lost.');
assert(string(T.ses(1))=="01",'Leading zero in session ID lost.');
assert(string(T.final_source_stage(1))=="auto");
assert(string(T.review_status(2))=="pending");
html=fileread(fullfile(O,'qc_report.html'));
assert(contains(html,'CICADA QC metadata snapshot'));
assert(contains(html,'sub-002/ses-02/foodpics_run-02'));
% Existing report and source tree must never be silently overwritten.
assertReject(cfg);
cfg.output_dir=E;
assertReject(cfg);
% No review log is allowed and must not fabricate decisions.
delete(rev);
cfg.output_dir=fullfile(base,'no_review');
r2=cicada_qc_report_v0_5(cfg);
assert(r2.pending==2 && r2.reviewed==0);
% Duplicate human decisions must cause an explicit error.
writeText(rev,sprintf([ ...
    'scan_key\treview_status\tfinal_source_stage\n', ...
    'sub-001/ses-01/rest\tpending\t\n', ...
    'sub-001/ses-01/rest\tpending\t\n']));
cfg.output_dir=fullfile(base,'duplicate_review');
assertReject(cfg);
assert(~isfolder(cfg.output_dir));
fprintf('MATLAB v0.5 QC report and review-safety test passed.\n');
end
function assertReject(cfg)
rejected=false;
try,cicada_qc_report_v0_5(cfg);catch,rejected=true;end
assert(rejected,'Expected unsafe/ambiguous operation to be rejected.');
end
function writeText(p,s)
[fid,msg]=fopen(p,'wt');assert(fid>0,msg);
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',s);
end
