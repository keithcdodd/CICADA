function result = cicada_mask_coverage_v0_1(cfg)
% CICADA_MASK_COVERAGE_V0_1 Cross-acquisition constrained-mask summaries.
% Standalone MATLAB-only DEVELOPMENT companion. Never modifies CICADA inputs.
% One deliberately specified, spatially aligned set of scan-level masks;
% the denominator is the number of masks/scan acquisitions, NOT participants.
%
% Required cfg.cicada_root: folder containing sub-* CICADA derivatives.
% Required cfg.scan_keys: explicit relative scan dirs, e.g.,
%                 {'sub-102/ses-01/rest','sub-103/ses-01/rest'}.
% Optional cfg.dry_run: true by default, still reads/validates mask images.
% Required to write cfg.output_dir: new empty destination OUTSIDE CICADA root.
% Outputs: mask_scan_manifest.tsv; coverage_count.nii.gz;
%          coverage_fraction.nii.gz; coverage_provenance.json.
%
% Masks must be 3D, binary, and on the exact same voxel grid/affine.
% No resampling, censoring, BOLD reading, or scan eligibility decisions.

if nargin~=1 || ~isstruct(cfg) || ~isscalar(cfg) || ...
        ~isfield(cfg,'cicada_root') || ~isfield(cfg,'scan_keys')
    error('CICADA:MaskCoverage:Config', ...
        'Provide cfg.cicada_root and explicit cfg.scan_keys.');
end
root = canonicalPath(char(cfg.cicada_root));
if ~isfolder(root), error('CICADA:MaskCoverage:Input','Missing root: %s',root);end
keys=string(cfg.scan_keys(:));
if isempty(keys) || any(ismissing(keys)) || any(strlength(keys)==0) || ...
        numel(unique(keys))~=numel(keys)
    error('CICADA:MaskCoverage:Keys','Scan keys must be nonempty and unique.');
end
for i=1:numel(keys)
    segments=split(replace(keys(i),'\','/'),'/');
    if numel(segments)<2 || numel(segments)>3 || ...
            ~startsWith(segments(1),'sub-') || ...
            (numel(segments)==3 && ~startsWith(segments(2),'ses-')) || ...
            any(segments=='.') || any(segments=='..') || any(strlength(segments)==0) || ...
            any(contains(segments,':')) || any(contains(segments,'~'))
        error('CICADA:MaskCoverage:Keys', ...
            'Unsafe or unsupported relative scan key: %s',keys(i));
    end
end
dryRun=true;
if isfield(cfg,'dry_run'),dryRun=logical(cfg.dry_run);end
if ~isscalar(dryRun),error('CICADA:MaskCoverage:Config','dry_run must be scalar.');end
out='';
if ~dryRun
    if ~isfield(cfg,'output_dir') || isempty(cfg.output_dir)
        error('CICADA:MaskCoverage:Config','output_dir required for writing.');
    end
    out=canonicalPath(char(cfg.output_dir));
    if strcmp(out,root) || startsWith(out,[root filesep]) || ...
            strcmp(root,out) || startsWith(root,[out filesep])
        error('CICADA:MaskCoverage:Safety','Output must be separate from source root.');
    end
    if isfolder(out) && ~isempty(nonDots(out))
        error('CICADA:MaskCoverage:Safety','Refusing nonempty output: %s',out);
    end
end

n=numel(keys);
if n>2^24
    error('CICADA:MaskCoverage:Count','Too many masks for exact single count output.');
end
counts=[]; refInfo=[]; refGrid=[]; refAffine=[]; refSpace='';
rows=cell(n,4);
for i=1:n
    scanDir=fullfile(root,strrep(char(keys(i)),'/',filesep));
    scanDir=canonicalPath(scanDir);
    if ~startsWith(scanDir,[root filesep])
        error('CICADA:MaskCoverage:Safety','Scan path escaped root.');
    end
    f=fullfile(scanDir,'funcmask_constrained.nii.gz');
    if ~isfile(f)
        f=fullfile(scanDir,'funcmask_constrained.nii');
    end
    if ~isfile(f)
        error('CICADA:MaskCoverage:Input','Mask missing for %s',keys(i));
    end
    info=niftiinfo(f);
    mask=niftiread(info);
    if numel(size(mask))~=3 || numel(info.ImageSize)~=3
        error('CICADA:MaskCoverage:Geometry','Mask must be 3D: %s',f);
    end
    if ~isfield(info,'Transform') || ~isprop(info.Transform,'T')
        error('CICADA:MaskCoverage:Geometry','Missing trusted affine: %s',f);
    end
    affine=double(info.Transform.T);
    if any(~isfinite(affine(:))) || ~isequal(size(affine),[4 4])
        error('CICADA:MaskCoverage:Geometry','Invalid affine: %s',f);
    end
    if ~isfield(info,'SpaceUnits') || isempty(info.SpaceUnits)
        error('CICADA:MaskCoverage:Geometry','Missing NIfTI spatial units: %s',f);
    end
    if ~isequal(size(mask),double(info.ImageSize))
        error('CICADA:MaskCoverage:Geometry','Image size/header disagree: %s',f);
    end
    V=double(mask);
    if any(~isfinite(V(:))) || any(~((abs(V(:))<=1e-6) | (abs(V(:)-1)<=1e-6)))
        error('CICADA:MaskCoverage:Values','Nonbinary or nonfinite mask: %s',f);
    end
    b=V>0.5;
    if i==1
        refInfo=info; refGrid=double(info.ImageSize);
        refAffine=affine; refSpace=string(info.SpaceUnits);
        counts=zeros(size(b),'single');
    else
        if ~isequal(double(info.ImageSize),refGrid) || ...
                ~strcmpi(string(info.SpaceUnits),refSpace) || ...
                max(abs(affine(:)-refAffine(:)))>1e-4
            error('CICADA:MaskCoverage:Geometry', ...
                'Spatial grid/affine mismatch for %s (no resampling).',keys(i));
        end
    end
    counts=counts+single(b);
    rows(i,:)={char(keys(i)),pathRelative(f,root),nnz(b),numel(b)};
end
frac=counts/single(n);
result=struct('scan_count',n,'grid_size',refGrid, ...
    'voxels_in_union',nnz(counts>0), ...
    'voxels_in_all',nnz(counts==n), ...
    'output_dir',out,'dry_run',dryRun);
fprintf('Mask coverage: %d scans, %d union voxels, %d common voxels.\n', ...
    n,result.voxels_in_union,result.voxels_in_all);
if dryRun
    fprintf('Dry run: exact mask grid and binary values checked; no files written.\n');
    return
end
if ~isfolder(out)
    [ok,msg]=mkdir(out);
    if ~ok,error('CICADA:MaskCoverage:Write','%s',msg);end
end
% Preserve NIfTI reference geometry; change only datatype/bit depth.
refInfo.Datatype='single'; refInfo.BitsPerPixel=32;
refInfo.ImageSize=refGrid;
if numel(refInfo.PixelDimensions)>3
    refInfo.PixelDimensions=refInfo.PixelDimensions(1:3);
end
if isfield(refInfo,'MultiplicativeScaling')
    refInfo.MultiplicativeScaling=1;
end
if isfield(refInfo,'AdditiveOffset')
    refInfo.AdditiveOffset=0;
end
% Match the existing CICADA 3D NIfTI writer's base-path convention.
niftiwrite(single(counts),fullfile(out,'coverage_count'),refInfo, ...
    'Compressed',true);
niftiwrite(single(frac),fullfile(out,'coverage_fraction'),refInfo, ...
    'Compressed',true);
if ~isfile(fullfile(out,'coverage_count.nii.gz')) || ...
        ~isfile(fullfile(out,'coverage_fraction.nii.gz'))
    error('CICADA:MaskCoverage:Write','Expected compressed mask maps missing.');
end
writeTSV(fullfile(out,'mask_scan_manifest.tsv'), ...
    {'scan_key','mask_relative_path','retained_voxels','grid_voxels'},rows);
prov=struct();
prov.SchemaVersion='0.1-experimental';
prov.Producer='cicada_mask_coverage_v0_1';
prov.NAcquisitions=n;
prov.SelectedScanKeys=cellstr(keys);
prov.ReferenceMask=rows{1,2};
prov.SpaceUnits=char(refSpace);
prov.GridSize=refGrid;
prov.VoxelToWorldAffine=refAffine;
prov.Meaning='descriptive aligned scan-mask count/fraction; not group exclusion';
prov.Denominator='number of explicitly selected scan acquisitions';
prov.GeneratedAtLocal=char(datetime('now','Format','yyyyMMdd_HHmmss'));
writeText(fullfile(out,'coverage_provenance.json'),jsonencode(prov));
fprintf('Saved new 3D coverage maps and manifest to %s\n',out);
end

function p=canonicalPath(p)
if ~usejava('jvm')
    error('CICADA:MaskCoverage:Java','MATLAB JVM required for path safety.');
end
p=char(java.io.File(p).getCanonicalPath());
end
function e=nonDots(d)
e=dir(d); e=e(~ismember({e.name},{'.','..'}));
end
function r=pathRelative(p,root)
if ~startsWith(p,[root filesep])
    error('CICADA:MaskCoverage:Safety','Mask outside source tree.');
end
r=strrep(p(numel(root)+2:end),filesep,'/');
end
function writeTSV(f,cols,rows)
if isfile(f),error('CICADA:MaskCoverage:Safety','Refuse overwrite.');end
[fid,msg]=fopen(f,'wt');
if fid<0,error('CICADA:MaskCoverage:Write','%s',msg);end
closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(cols,sprintf('\t')));
for j=1:size(rows,1)
    fprintf(fid,'%s\t%s\t%d\t%d\n',rows{j,1},rows{j,2},rows{j,3},rows{j,4});
end
end
function writeText(f,s)
if isfile(f),error('CICADA:MaskCoverage:Safety','Refuse overwrite.');end
[fid,msg]=fopen(f,'wt');
if fid<0,error('CICADA:MaskCoverage:Write','%s',msg);end
closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',s);
end
