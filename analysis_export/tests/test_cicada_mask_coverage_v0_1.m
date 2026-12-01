function test_cicada_mask_coverage_v0_1()
% End-to-end synthetic NIfTI test, including output geometry and safeguards.
base=tempname(); mkdir(base);
cleaner=onCleanup(@()rmdir(base,'s')); %#ok<NASGU>
root=fullfile(base,'cicada');
keys={'sub-001/ses-01/rest','sub-002/ses-01/rest'};
A=zeros(4,4,3,'uint8'); B=A;
A(1:2,1:2,:)=1; B(2:3,2:3,:)=1;
for i=1:2
    d=fullfile(root,strrep(keys{i},'/',filesep));
    mkdir(d);
    if i==1,V=A;else,V=B;end
    niftiwrite(V,fullfile(d,'funcmask_constrained'), 'Compressed',true);
end
cfg=struct('cicada_root',root,'scan_keys',{keys},'dry_run',true);
r=cicada_mask_coverage_v0_1(cfg);
assert(r.scan_count==2 && r.voxels_in_union==21 && r.voxels_in_all==3);
assert(~isfolder(fullfile(base,'export')));
cfg.output_dir=fullfile(base,'export'); cfg.dry_run=false;
r=cicada_mask_coverage_v0_1(cfg);
assert(r.voxels_in_union==21 && r.voxels_in_all==3);
C=niftiread(fullfile(cfg.output_dir,'coverage_count.nii.gz'));
F=niftiread(fullfile(cfg.output_dir,'coverage_fraction.nii.gz'));
assert(isequal(size(C),[4 4 3]) && max(abs(double(C(:)) - double(A(:)+B(:))))<1e-6);
assert(max(abs(double(F(:)) - double(C(:))/2))<1e-6);
ref=niftiinfo(fullfile(root,'sub-001','ses-01','rest','funcmask_constrained.nii.gz'));
out=niftiinfo(fullfile(cfg.output_dir,'coverage_fraction.nii.gz'));
assert(isequal(ref.ImageSize,out.ImageSize));
assert(max(abs(ref.Transform.T(:)-out.Transform.T(:)))<1e-4);
assert(isfile(fullfile(cfg.output_dir,'mask_scan_manifest.tsv')));
assert(isfile(fullfile(cfg.output_dir,'coverage_provenance.json')));
% Verify non-destructive behavior and group-member validation.
failed=false;
try,cicada_mask_coverage_v0_1(cfg);catch ME,failed=strcmp(ME.identifier,'CICADA:MaskCoverage:Safety');end
assert(failed,'Reusing a nonempty output must fail.');
cfg.output_dir=fullfile(root,'anything');
failed=false;
try,cicada_mask_coverage_v0_1(cfg);catch ME,failed=strcmp(ME.identifier,'CICADA:MaskCoverage:Safety');end
assert(failed,'Writing within CICADA root must fail.');
cfg.dry_run=true;cfg.scan_keys={keys{1},'sub-003/ses-01/rest'};
failed=false;
try,cicada_mask_coverage_v0_1(cfg);catch ME,failed=strcmp(ME.identifier,'CICADA:MaskCoverage:Input');end
assert(failed,'Missing requested scan masks must fail.');
fprintf('MATLAB v0.1 constrained-mask coverage synthetic NIfTI test passed.\n');
end
