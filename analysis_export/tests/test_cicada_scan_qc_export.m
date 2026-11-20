function test_cicada_scan_qc_export()
% Small synthetic metadata-only smoke test; no real image processing.
% Run from the folder containing cicada_scan_qc_export.m.
base = tempname;
root = fullfile(base, 'derivatives', 'cicada');
scan = fullfile(root, 'sub-001', 'ses-01', 'rest');
cleaned = fullfile(scan, 'cleaned');
mkdir(cleaned);
cleanup = onCleanup(@() rmdir(base, 's')); %#ok<NASGU>

confPath = fullfile(scan, 'confounds_timeseries.tsv');
fid = fopen(confPath, 'wt');
assert(fid > 0);
fprintf(fid, ['framewise_displacement\tdvars\tstd_dvars\trmsd\t' ...
    'motion_outlier00\tnon_steady_state_outlier00\n']);
fprintf(fid, 'n/a\tn/a\tn/a\tn/a\t0\t1\n');
fprintf(fid, '0.10\t10\t1\t0.01\t0\t0\n');
fprintf(fid, '0.30\t12\t1.2\t0.02\t1\t0\n');
fclose(fid);

sidecar = fullfile(cleaned, ...
    'sub-001_ses-01_task-rest_CICADA_auto_nonagg_bold.json');
provenance = struct();
provenance.ProvenanceSchemaVersion = '1.0';
provenance.Pipeline = struct('Stage','AutoCICADA', ...
    'Git',struct('Commit','synthetic','Branch','main','Dirty',false));
provenance.RepetitionTime = 2;
provenance.ICSelection = struct('Method','automatic', ...
    'SignalICs',[1 4], 'NoiseICs',[2 3]);
provenance.Denoising = struct('Tool','FSL fsl_regfilt','Mode','nonaggressive');
fid = fopen(sidecar, 'wt'); assert(fid > 0);
fprintf(fid, '%s\n', jsonencode(provenance)); fclose(fid);

cfg = struct('cicada_root', root, 'dry_run', true);
a = cicada_scan_qc_export(cfg);
assert(a.scan_count==1 && a.source_count==1 && a.qc_count==1);
assert(~isfolder(fullfile(base, 'export')));

cfg.output_dir = fullfile(base, 'export');
cfg.dry_run = false;
b = cicada_scan_qc_export(cfg);
assert(~b.dry_run && b.scan_count==1 && b.source_count==1 && b.qc_count==1);
assert(isfile(fullfile(cfg.output_dir,'scan_manifest.tsv')));
assert(isfile(fullfile(cfg.output_dir,'source_manifest.tsv')));
assert(isfile(fullfile(cfg.output_dir,'scan_qc_summary.tsv')));
content = fileread(fullfile(cfg.output_dir,'scan_qc_summary.tsv'));
assert(contains(content,'fd_gt_0p2mm_n'));
assert(contains(content,sprintf('\t3\t6\t2\t0.2\t0.2\t0.3\t')));

cfg.output_dir = fullfile(root,'bad_export');
rejected=false;
try
    cicada_scan_qc_export(cfg);
catch
    rejected=true;
end
assert(rejected,'Expected output-inside-source protection.');
fprintf('MATLAB metadata-only smoke test passed.\n');
end
