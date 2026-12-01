function test_cicada_group_reference_cache_v01()
% Synthetic cache-mechanics test: no CICADA imaging or Group outputs edited.
% This tests cache identity, copied payload, corruption misses, no overwrite.
% It does not validate the numerical detrending/smoothing algorithm.
assert(exist('cicada_group_reference_cache_v01','file')==2, ...
    'Add development group_qc/ to the MATLAB path first.');
base=tempname;mkdir(base);
cleanup=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
srcDir=fullfile(base,'source'); mkdir(srcDir);
dest1=fullfile(base,'group_1'); mkdir(dest1);
dest2=fullfile(base,'group_2'); mkdir(dest2);
cache=fullfile(base,'shared_cache');
source=local_gz(srcDir,'original.nii',uint8(1:120));
mask=local_gz(srcDir,'mask.nii',uint8(1:90));
prepared=local_gz(dest1,'d_original.nii',uint8(200:-1:2));

cfg=struct('CacheDir',cache, ...
    'ScanKey','sub-001_ses-01_task-rest', ...
    'Kind','original','SourceBOLD',source,'FunctionalMask',mask, ...
    'SmoothingFWHMmm',0,'FpassHz',[0.008 0.15], ...
    'DetrendDegree',2,'VoxelwiseScaleFlag',0, ...
    'DestinationDir',dest1,'PreparedBOLD',prepared);

r=cicada_group_reference_cache_v01('lookup',cfg);
assert(~r.Hit,'Cold cache unexpectedly hit.');
s=cicada_group_reference_cache_v01('save',cfg);
assert(s.Saved,'Cold cache did not publish.');
s2=cicada_group_reference_cache_v01('save',cfg);
assert(~s2.Saved,'Duplicate save overwrote existing entry.');

cfg.DestinationDir=dest2;
r=cicada_group_reference_cache_v01('lookup',cfg);
assert(r.Hit && isfile(r.PreparedBOLD),'Verified cache lookup failed.');
assert(strcmpi(cicada_group_gzip_payload_sha256(r.PreparedBOLD), ...
    cicada_group_gzip_payload_sha256(prepared)), ...
    'Cached copy changed NIfTI payload.');

% New settings must be a separate cache key and must not reuse old data.
cfg.SmoothingFWHMmm=1;
rNew=cicada_group_reference_cache_v01('lookup',cfg);
assert(~rNew.Hit,'Changed normalization incorrectly hit old cache.');
cfg.SmoothingFWHMmm=0;

% Damage cached compressed payload: lookup must not approve it.
old=char(s.CacheBOLD);
fid=fopen(old,'r+b');assert(fid>=0,'Cannot corrupt test cache.');
assert(fseek(fid,-6,'eof')==0,'Cannot seek cache checksum.');
b=fread(fid,1,'uint8');
assert(fseek(fid,-6,'eof')==0,'Cannot re-seek cache checksum.');
fwrite(fid,bitxor(uint8(b),uint8(255)));fclose(fid);
third=fullfile(base,'group_3');mkdir(third);
cfg.DestinationDir=third;
rBad=cicada_group_reference_cache_v01('lookup',cfg);
assert(~rBad.Hit,'Corrupted cached image incorrectly hit.');
assert(isempty(dir(fullfile(third,'*.nii.gz'))), ...
    'Corrupt cache incorrectly published output.');

fprintf('PASS: reference cache cold/save/reuse, changed settings, and corruption rejection.\n');
end

function p=local_gz(folder,name,bytes)
p0=fullfile(folder,name);
fid=fopen(p0,'wb'); assert(fid>=0,'Cannot write test input.');
fwrite(fid,bytes);fclose(fid);
files=gzip(p0);
assert(numel(files)==1,'Failed to gzip synthetic test file.');
p=char(files{1});
delete(p0);
end

function local_cleanup(folder)
if isfolder(folder),rmdir(folder,'s');end
end
