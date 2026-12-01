function test_cicada_research_export_v0_7()
% Integrated synthetic smoke test. Requires MATLAB niftiinfo/niftiwrite.
% Exercises two sources, descriptive QC, valid 3D mask maps and no overwrite.
base=tempname();
root=fullfile(base,'cicada');
cleanup=onCleanup(@() rmdir(base,'s')); %#ok<NASGU>
keys={'sub-001/ses-01/rest','sub-002/ses-01/rest'};
A=zeros(4,4,3,'uint8');B=A;
A(1:2,1:2,:)=1;B(2:3,2:3,:)=1;
for i=1:2
    scan=fullfile(root,strrep(keys{i},'/',filesep));
    cleaned=fullfile(scan,'cleaned');
    mkdir(cleaned);
    f=fullfile(scan,'confounds_timeseries.tsv');
    writeFixture(f,sprintf([ ...
        'framewise_displacement\tdvars\tstd_dvars\trmsd\n', ...
        'n/a\tn/a\tn/a\tn/a\n', ...
        '0.1\t5\t1\t0.01\n', ...
        '0.4\t8\t1.3\t0.04\n']));
    name=sprintf('sub-%03d_ses-01_task-rest_CICADA_auto_nonagg_bold.json',i);
    p=struct('ProvenanceSchemaVersion','1.0', ...
        'Pipeline',struct('Stage','AutoCICADA', ...
           'Git',struct('Commit','TEST','Dirty',false)), ...
        'ICSelection',struct('SignalICs',[1 3], ...
          'NoiseICs',[2 4]));
    writeFixture(fullfile(cleaned,name),jsonencode(p));
    mkdir(fullfile(scan,'ic_auto_selection'));
    writeFixture(fullfile(scan,'ic_auto_selection', ...
        'compare_auto_cleaning.csv'),sprintf([ ...
        'Row,Before,After\nBOLDfreq,0.3,0.7\nFD_Corr,0.15,0.04\n']));
    if i==1,V=A;else,V=B;end
    niftiwrite(V,fullfile(scan,'funcmask_constrained'), ...
        'Compressed',true);
end
out=fullfile(base,'export');
cfg=struct('cicada_root',root,'output_dir',out, ...
    'dataset_id','synthetic-generic-study', ...
    'mask_scan_keys',{keys},'fd_thresholds',[0.2 0.5], ...
    'dry_run',true);
r=cicada_research_export(cfg);
assert(r.dry_run && r.qc.scan_count==2 && ...
    r.mask.voxels_in_union==21 && r.mask.voxels_in_all==3);
assert(~isfolder(out),'Dry run created the output folder.');
cfg.dry_run=false;
r=cicada_research_export(cfg);
assert(r.qc.scan_count==2 && r.qc.qc_count==2 && ...
    r.qc.stage_summary_count==2 && r.mask.scan_count==2);
assert(isfile(fullfile(out,'qc','scan_manifest.tsv')));
assert(isfile(fullfile(out,'qc','qc_snapshot_v0_5','qc_report.html')));
assert(isfile(fullfile(out,'masks','coverage_fraction.nii.gz')));
assert(isfile(fullfile(out,'export_provenance.json')));
assert(isfile(fullfile(out,'README.txt')));
F=niftiread(fullfile(out,'masks','coverage_fraction.nii.gz'));
assert(nnz(F==1)==3 && nnz(F>0)==21);
P=jsondecode(fileread(fullfile(out,'export_provenance.json')));
assert(strcmp(P.DatasetId,'synthetic-generic-study'));
assert(strcmp(P.ExportSchemaVersion,'0.7-development'));
assert(isfield(P,'InventoryCountChangedBetweenPasses') && ...
    ~P.InventoryCountChangedBetweenPasses);
assert(isfield(P,'IsFrozenManuscriptSnapshot') && ...
    ~P.IsFrozenManuscriptSnapshot);
assert(~r.inventory_count_changed);
rejected=false;
try,cicada_research_export(cfg);
catch ME,rejected=strcmp(ME.identifier,'CICADA:ResearchExport:Safety');end
assert(rejected,'Existing output should not be overwritten.');
cfg.output_dir=fullfile(root,'test_bad');
rejected=false;
try,cicada_research_export(cfg);
catch ME,rejected=strcmp(ME.identifier,'CICADA:ResearchExport:Safety');end
assert(rejected,'Writing into CICADA source must be refused.');
fprintf('MATLAB v0.7 repository-integrated QC + mask export smoke test passed.\n');
end
function writeFixture(path,s)
[fid,msg]=fopen(path,'wt');assert(fid>0,msg);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',s);
end
