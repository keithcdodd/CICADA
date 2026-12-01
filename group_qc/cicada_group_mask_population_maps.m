function R = cicada_group_mask_population_maps(cfg)
% CICADA_GROUP_MASK_POPULATION_MAPS  Descriptive Group mask QC summaries.
% DEVELOPMENT: independently test before use in a public Group pipeline.
%
% Uses exactly one 3D BINARY mask for each successfully QC-processed row.
% Distinguishes all QC-processed scans from the image_keep Group-ICA subset.
% Reuses the established group_funcmask_fraction.nii.gz as the canonical
% retained fraction map; DOES NOT duplicate it. No 4D BOLD or 4D mask stack.
% Only uses paths supplied explicitly by the Group caller. Fails closed on
% missing inputs, mismatched grid/affine, nonbinary masks, or output reuse.
%
% cfg.maskFiles         1xN cellstr paths, in FINAL QC-row order
% cfg.scanKeys          1xN string/cellstr unique acquisition keys
% cfg.imageKeep         Nx1 logical selected flags, same order
% cfg.keptFractionFile  existing canonical retained fraction 3D NIfTI
% cfg.outputDir         NEW directory, not inside source mask directories
% cfg.writeOutputs      logical false => dry run (default)
%
% Generates when writeOutputs=true:
% group_funcmask_kept_count.nii.gz (single, exact integer counts <= 2^24)
% group_funcmask_all_count.nii.gz and _all_fraction.nii.gz ONLY if the
% cohort includes excluded scans. Otherwise all == kept; the provenance
% points to canonical kept products without redundant images.
% mask_population_manifest.tsv and mask_population_provenance.json.

assert(nargin==1 && isstruct(cfg) && isscalar(cfg), 'Expected cfg scalar struct.');
need = {'maskFiles','scanKeys','imageKeep','keptFractionFile','outputDir'};
assert(all(isfield(cfg,need)), 'Missing required population-mask config field.');
if ~isfield(cfg,'writeOutputs'), cfg.writeOutputs=false; end
assert(islogical(cfg.writeOutputs) && isscalar(cfg.writeOutputs), ...
    'cfg.writeOutputs must be scalar logical.');
files = string(cfg.maskFiles(:));
keys = string(cfg.scanKeys(:));
keep = cfg.imageKeep(:);
assert(islogical(keep), 'imageKeep must be logical.');
n = numel(files);
assert(n>0 && numel(keys)==n && numel(keep)==n, ...
    'QC rows, scan keys, masks, and keep flags must match.');
assert(all(~ismissing(files) & strlength(strtrim(files))>0) && ...
       all(~ismissing(keys) & strlength(strtrim(keys))>0), ...
    'Blank mask filename or scan key.');
assert(numel(unique(keys))==n && numel(unique(files))==n, ...
    'Duplicate scan key or mask path.');
assert(nnz(keep)>0, 'No retained scans: canonical retained fraction unavailable.');
assert(all(arrayfun(@(p)isfile(p),files)), 'A Group mask input is missing.');
keptFracFile = string(cfg.keptFractionFile);
assert(isscalar(keptFracFile) && isfile(keptFracFile), ...
    'Canonical kept fraction map not found.');
out = string(cfg.outputDir);
assert(isscalar(out) && strlength(out)>0, 'A new outputDir is required.');
if cfg.writeOutputs
    assert(~isfolder(out) && ~isfile(out), ...
        'Refusing existing population-mask output directory.');
end
% Keep results external to original masks, and prevent accidental source
% directory reuse (not a generic filesystem security boundary).
for i=1:n
    sourceDir = string(fileparts(files(i)));
    assert(~strcmp(char(out),char(sourceDir)) && ...
        ~startsWith(out, sourceDir + string(filesep)), ...
        'Output cannot be inside a source-mask directory.');
end

base = niftiinfo(char(files(1)));
assert(numel(base.ImageSize)==3, 'Expected 3D mask image.');
% niftiinfo.Transform is normally an affine3d OBJECT, not a struct.
% Validate via a shared accessor that also supports affinetform3d.
baseAffine=local_affine(base,char(files(1)));
assert(isfield(base,'SpaceUnits') && isfield(base,'PixelDimensions'), ...
    'Mask spatial units/voxel sizes unavailable.');
assert(all(isfinite(base.PixelDimensions(1:3))) && ...
    all(base.PixelDimensions(1:3)>0), 'Invalid voxel sizes.');
assert(prod(double(base.ImageSize)) < 1e8, 'Unexpectedly large mask grid.');
allCount = zeros(base.ImageSize,'single');
keptCount = zeros(base.ImageSize,'single');
for i=1:n
    h=niftiinfo(char(files(i)));
    local_check_grid(base,h,char(files(i)));
    a=niftiread(h);
    assert(isequal(size(a),double(base.ImageSize)), 'Mask dimensions differ.');
    assert(isnumeric(a) || islogical(a), 'Mask is nonnumeric.');
    assert(all(isfinite(double(a(:))) & (a(:)==0 | a(:)==1)), ...
        'Mask is not verified binary: %s',char(files(i)));
    m=single(a);
    allCount=allCount+m;
    if keep(i), keptCount=keptCount+m; end
end
assert(n <= 2^24, 'Scan count exceeds exact single-precision integer range.');
% Check against Group's existing legacy retained fraction product.
refInfo=niftiinfo(char(keptFracFile));
local_check_grid(base,refInfo,char(keptFracFile));
ref=single(niftiread(refInfo));
expected=keptCount/single(nnz(keep));
assert(all(isfinite(ref(:))) && all(ref(:)>=-1e-5 & ref(:)<=1+1e-5), ...
    'Existing retained fraction is not finite or in [0,1].');
err=max(abs(ref(:)-expected(:)));
assert(err<=1e-5, ...
    'Existing retained fraction differs from verified masks (max %.7g).',err);

ids=table(keys,files,keep,(1:n).', ...
    'VariableNames',{'scan_key','source_mask','image_keep','qc_row'});
R=struct('DryRun',~cfg.writeOutputs,'QCProcessed',n, ...
    'SelectedForGroupICA',nnz(keep),'ExcludedAfterQC',nnz(~keep), ...
    'GridSize',double(base.ImageSize),'ExistingKeptFractionMaxAbsDifference',double(err), ...
    'AllEqualsKept',all(keep),'OutputDir',char(out), ...
    'MaskManifest',ids,'AllCountFile','', 'AllFractionFile','', ...
    'KeptCountFile','', 'KeptFractionFile',char(keptFracFile));
if ~cfg.writeOutputs
    fprintf('MASK POPULATION PREFLIGHT PASS: %d QC rows, %d kept; fraction error %.3g\n', ...
        n,nnz(keep),err);
    return;
end
[ok,msg]=mkdir(char(out));
assert(ok,'Cannot create new mask-population output: %s',msg);
R.KeptCountFile=char(fullfile(out,'group_funcmask_kept_count.nii.gz'));
local_write_count(keptCount,base,fullfile(out,'group_funcmask_kept_count'));
if all(keep)
    R.AllCountFile=R.KeptCountFile;
    R.AllFractionFile=R.KeptFractionFile;
else
    R.AllCountFile=char(fullfile(out,'group_funcmask_all_count.nii.gz'));
    R.AllFractionFile=char(fullfile(out,'group_funcmask_all_fraction.nii.gz'));
    local_write_count(allCount,base,fullfile(out,'group_funcmask_all_count'));
    local_write_count(allCount/single(n),base,fullfile(out,'group_funcmask_all_fraction'));
end
manifestFile=fullfile(out,'mask_population_manifest.tsv');
writetable(ids,char(manifestFile),'FileType','text','Delimiter',sprintf('\t'));
prov=rmfield(R,'MaskManifest');
prov.Method='Verified 3D binary-mask voxel count/fraction, no resampling';
prov.DenominatorAll=n;
prov.DenominatorKept=nnz(keep);
prov.Manifest=char(manifestFile);
prov.CreatedAtLocal=char(datetime('now','Format','yyyyMMdd_HHmmss'));
provFile=fullfile(out,'mask_population_provenance.json');
fid=fopen(char(provFile),'wt');
assert(fid>0,'Cannot write mask-population provenance.');
cleanup=onCleanup(@()fclose(fid));
assert(fprintf(fid,'%s\n',jsonencode(prov))>0,'Failed writing provenance.');
clear cleanup
fprintf('MASK POPULATION EXPORTED: %d QC rows / %d kept; %s\n',n,nnz(keep),out);
end

function local_check_grid(base,other,filename)
assert(numel(other.ImageSize)==3 && isequal(other.ImageSize,base.ImageSize), ...
    'Image dimensions differ: %s',filename);
baseAffine=local_affine(base,'reference mask');
otherAffine=local_affine(other,filename);
assert(max(abs(otherAffine(:)-baseAffine(:)))<=1e-4, ...
    'Affine differs: %s',filename);
assert(strcmpi(char(other.SpaceUnits),char(base.SpaceUnits)), ...
    'Spatial units differ: %s',filename);
assert(max(abs(other.PixelDimensions(1:3)-base.PixelDimensions(1:3)))<=1e-4, ...
    'Voxel sizes differ: %s',filename);
end


function A=local_affine(info,filename)
% Return a 4x4 postmultiply-form affine for consistent comparisons.
% NIfTI metadata uses affine3d.T on common MATLAB releases (property,
% not struct field). Also accept the premultiply affinetform3d.A form.
assert(isfield(info,'Transform') && ~isempty(info.Transform), ...
    'Missing affine: %s',filename);
tr=info.Transform;
if isobject(tr) && isprop(tr,'T')
    A=double(tr.T);
elseif isstruct(tr) && isfield(tr,'T')
    A=double(tr.T);
elseif isobject(tr) && isprop(tr,'A')
    A=double(tr.A.');
elseif isstruct(tr) && isfield(tr,'A')
    A=double(tr.A.');
else
    error('CICADA:MaskPopulation:AffineType', ...
        'Unsupported NIfTI affine representation (%s): %s',class(tr),filename);
end
assert(isnumeric(A) && isequal(size(A),[4 4]) && all(isfinite(A(:))), ...
    'Mask affine not available or invalid: %s',filename);
assert(max(abs(A(1:3,4)))<=1e-6 && abs(A(4,4)-1)<=1e-6, ...
    'Invalid postmultiply affine geometry: %s',filename);
end

function local_write_count(vol,base,outStem)
info=base;
info.Datatype='single';
info.BitsPerPixel=32;
niftiwrite(single(vol),char(outStem),info,'Compressed',true);
written = char(string(outStem)+".nii.gz");
assert(isfile(written), 'Expected compressed NIfTI not written.');
local_check_grid(base,niftiinfo(written),written);
end
