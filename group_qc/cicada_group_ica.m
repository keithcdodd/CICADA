function R = cicada_group_ica(cfg)
% CICADA_GROUP_ICA  Independently run Group MELODIC/network QC on frozen Group QC inputs.
% Example:
%   cfg = struct('groupDir', '/path/to/existing/group/output', ...
%                'cicadaHome', '/path/to/subject/cicada/derivatives', ...
%                'redoMelodic', false);
%   R = cicada_group_ica(cfg);
%
% Requires a completed Group QC-only (or full) directory with a frozen
% group_ica_input_manifest.mat. No subject-level preparation or Group QC is
% performed here. Selected image hashes, mask, order, and QC selection are
% revalidated before any MELODIC operation, including reuse.
%
% Preserve previous Group network assignment/ranking algorithm. Its maps
% remain exploratory, not independently validated inferential ROIs.
assert(isstruct(cfg) && isscalar(cfg) && isfield(cfg,'groupDir'), ...
    'CICADA:GroupICAConfig','cfg.groupDir is required.');
output_dir=char(string(cfg.groupDir));
assert(isfolder(output_dir),'CICADA:GroupICAGroupDir', ...
    'Group QC output missing: %s',output_dir);
assert(isfile(fullfile(output_dir,'group_qc.mat')), ...
    'CICADA:GroupICAMissingQC','Completed Group QC snapshot is missing.');
assert(isfile(fullfile(output_dir,'qc_data.mat')), ...
    'CICADA:GroupICAMissingQC','Original Group QC tables are missing.');
assert(isfield(cfg,'cicadaHome') && isfolder(char(string(cfg.cicadaHome))), ...
    'CICADA:GroupICAConfig','cfg.cicadaHome must be an existing directory.');
cicada_home=char(string(cfg.cicadaHome));
redo_melodic=false;
if isfield(cfg,'redoMelodic') && ~isempty(cfg.redoMelodic)
    redo_melodic=cfg.redoMelodic;
end
assert((islogical(redo_melodic) || isnumeric(redo_melodic)) && ...
    isscalar(redo_melodic) && isfinite(double(redo_melodic)) && ...
    any(double(redo_melodic)==[0 1]), ...
    'CICADA:GroupICAConfig','redoMelodic must be true/false.');
redo_melodic=logical(redo_melodic);
preflightOnly=false;
if isfield(cfg,'preflightOnly') && ~isempty(cfg.preflightOnly)
    preflightOnly=cfg.preflightOnly;
end
assert((islogical(preflightOnly) || isnumeric(preflightOnly)) && ...
    isscalar(preflightOnly) && isfinite(double(preflightOnly)) && ...
    any(double(preflightOnly)==[0 1]), ...
    'CICADA:GroupICAConfig','preflightOnly must be true/false.');
preflightOnly=logical(preflightOnly);
S=load(fullfile(output_dir,'group_qc.mat'),'Group_QC');
assert(isfield(S,'Group_QC'),'CICADA:GroupICAMissingQC', ...
    'group_qc.mat lacks Group_QC.');
Group_QC=S.Group_QC;
M=cicada_group_ica_manifest('verify',output_dir,Group_QC);
S=load(fullfile(output_dir,'qc_data.mat'),'group_qc_table');
assert(isfield(S,'group_qc_table'),'CICADA:GroupICAMissingQC', ...
    'qc_data.mat lacks group_qc_table.');
group_qc_table=S.group_qc_table;
image_keep=logical(Group_QC.Images_Used(:));
assert(height(group_qc_table)==numel(image_keep), ...
    'CICADA:GroupICAMissingQC','Raw Group QC rows do not match selection.');
data_files=M.SelectedFiles;
assert(~isempty(data_files),'CICADA:GroupICAEmptySelection', ...
    'There are no scans selected for Group ICA.');
% Group ICA ranking reads additional subject-level data, so verify both
% their immutable QC-stage hashes and the supplied subject-level root.
selectedRecords=Group_QC.Provenance.Runs(image_keep);
for k=1:numel(selectedRecords)
    expectedDir=fullfile(cicada_home, ...
        ['sub-',regexprep(char(string(selectedRecords(k).Subject)),'^sub-','')], ...
        ['ses-',regexprep(char(string(selectedRecords(k).Session)),'^ses-','')], ...
        char(string(selectedRecords(k).Task)));
    assert(strcmp(expectedDir,M.RankingEvidence(k).TaskDir), ...
        'CICADA:GroupICARootMismatch', ...
        'cfg.cicadaHome does not match Group QC ranking-source lineage.');
    e=M.RankingEvidence(k);
    assert(isfile(e.NotGM) && isfile(e.Confounds) && ...
        isfile(e.DecisionVariables), ...
        'CICADA:GroupICARankingInputMissing', ...
        'Selected acquisition lacks Group IC ranking input: %s',e.TaskDir);
end

% Use the producer's selected output images, not a newly discovered roster.
group_funcmask_file=M.MaskFile;
I=niftiinfo(data_files{1});
assert(numel(I.PixelDimensions)>=4, 'CICADA:GroupICATiming', ...
    'Selected BOLD lacks a 4-D TR.');
tr=double(I.PixelDimensions(4));
assert(isfinite(tr) && tr>0,'CICADA:GroupICATiming', ...
    'Selected BOLD TR is invalid.');
for k=2:numel(data_files)
    J=niftiinfo(data_files{k});
    assert(numel(J.PixelDimensions)>=4 && ...
        abs(double(J.PixelDimensions(4))-tr)<1e-6, ...
        'CICADA:GroupICATiming','Selected Group BOLD files have different TRs.');
end

smoothing_kernel=Group_QC.Provenance.Configuration.SmoothingFWHMmm;
voxelwise_scale_flag=Group_QC.Provenance.Configuration.VoxelwiseScalingEnabled;
fpass=Group_QC.temporal_requested_fpass_hz;
detrended_degree=Group_QC.temporal_detrend_degree;
temporal_cleanup_mode=Group_QC.temporal_cleanup_mode;

source_root=fileparts(fileparts(mfilename('fullpath')));
background_file=fullfile(source_root,'templates', ...
    'mni_icbm152_nlin_asym_09c', ...
    'mni_icbm152_t1_tal_nlin_asym_09c.nii.gz');
if isfield(cfg,'backgroundFile') && ~isempty(cfg.backgroundFile)
    background_file=char(string(cfg.backgroundFile));
end
network_file=fullfile(cicada_home,'templates', ...
    ['network_template_', char(string(Group_QC.Provenance.Configuration.TaskName)), '.nii.gz']);
if isfield(cfg,'networkFile') && ~isempty(cfg.networkFile)
    network_file=char(string(cfg.networkFile));
end
assert(isfile(background_file) && isfile(network_file), ...
    'CICADA:GroupICAAtlasMissing', ...
    'Required Group ICA background/network template is missing.');
cicada_assert_nifti_geometry(group_funcmask_file,network_file);

% A changed atlas/template must also invalidate existing MELODIC reuse.
Group_ICA_command=sprintf(['melodic --in="$(cat image_names.txt)" ' ...
    '--outdir=melodic --Ostats -m group_funcmask.nii.gz ' ...
    '--bgimage=mni_resampled.nii.gz --nobet --mmthresh=0.5 ' ...
    '--report --tr=%.12g'],tr);
GroupICAInputs=struct();
GroupICAInputs.SchemaVersion='2.0';
GroupICAInputs.FrozenManifestSHA256=cicada_task_glm_sha256( ...
    fullfile(output_dir,'group_ica_input_manifest.mat'));
GroupICAInputs.SelectedBOLDContents=M.SelectedContentSHA256;
GroupICAInputs.MaskContentSHA256=M.MaskContentSHA256;
GroupICAInputs.BackgroundSHA256=cicada_task_glm_sha256(background_file);
GroupICAInputs.NetworkTemplateSHA256=cicada_task_glm_sha256(network_file);
GroupICAInputs.DataFiles=string(data_files(:));
GroupICAInputs.SmoothingKernel=smoothing_kernel;
GroupICAInputs.Fpass=fpass;
GroupICAInputs.DetrendDegree=detrended_degree;
GroupICAInputs.VoxelwiseScaleFlag=voxelwise_scale_flag;
GroupICAInputs.TemporalCleanupMode=string(temporal_cleanup_mode);
GroupICAInputs.TR=tr;
GroupICAInputs.Command=string(Group_ICA_command);
existingICA=fullfile(output_dir,'melodic','melodic_IC.nii.gz');
icaInputsFile=fullfile(output_dir,'melodic','cicada_group_ica_inputs.mat');

% Verify before any output changes. Missing/legacy attestation is not a
% recoverable cache miss; the operator must request an explicit rerun.
if ~redo_melodic && isfile(existingICA)
    if ~isfile(icaInputsFile)
        error('CICADA:UnverifiedGroupMELODIC', ...
            'Existing Group MELODIC lacks a content-verified input record. Rerun with redoMelodic=true.');
    end
    P=load(icaInputsFile,'GroupICAInputs');
    if ~isfield(P,'GroupICAInputs') || ...
            ~isequaln(P.GroupICAInputs,GroupICAInputs)
        error('CICADA:StaleGroupMELODIC', ...
            'Group MELODIC inputs/content/settings changed. Rerun with redoMelodic=true.');
    end
end

% All requested input verification is complete. Preflight must not create
% figures, launch FSL, or modify any Group output.
if preflightOnly
    R=struct('GroupDir',output_dir,'FrozenSelectionVerified',true, ...
        'SelectedCount',numel(data_files), ...
        'MelodicInvoked',false, ...
        'InputManifestSHA256',GroupICAInputs.FrozenManifestSHA256, ...
        'OutputICMap',existingICA);
    fprintf('Group ICA preflight verified: %d frozen scans.\n',numel(data_files));
    return;
end

% Work inside this completed Group QC directory; do not modify source
% derivatives or change the caller's current directory permanently.
previousDir=pwd;
cd(output_dir);
cleanupDir=onCleanup(@()cd(previousDir)); %#ok<NASGU>

% Reference image is for MELODIC report rendering, not a new network atlas.
flirt_command=sprintf('flirt -ref "%s" -in "%s" -out "%s" -usesqform -applyxfm', ...
    group_funcmask_file,background_file,fullfile(output_dir,'mni_resampled.nii.gz'));
[status,msg]=call_fsl(flirt_command);
if status~=0
    error('CICADA:GroupICABackgroundFailure', ...
        'Group ICA background preparation failed: %s',char(string(msg)));
end

group_melodic_invoked=false;
if redo_melodic || ~isfile(existingICA)
    if isfolder('melodic')
        % Do not silently delete a pre-existing MELODIC directory. Re-run
        % creates output in a fresh staging directory, preserving old data
        % if execution fails. A successful stage is then promoted.
        staging=fullfile(output_dir, ...
            ['melodic_stage_',char(java.util.UUID.randomUUID)]);
    else
        staging=fullfile(output_dir,'melodic');
    end
    cmd=strrep(Group_ICA_command,'--outdir=melodic', ...
        ['--outdir="',staging,'"']);
    fprintf('Group ICA: running MELODIC on %d frozen inputs.\n',numel(data_files));
    group_melodic_invoked=true;
    [status,msg]=call_fsl(cmd);
    if status~=0 || ~isfile(fullfile(staging,'melodic_IC.nii.gz'))
        error('CICADA:GroupMELODICFailed', ...
            'Group MELODIC did not complete: %s',char(string(msg)));
    end
    if ~strcmp(staging,fullfile(output_dir,'melodic'))
        backup=fullfile(output_dir, ...
            ['melodic_backup_',char(java.util.UUID.randomUUID)]);
        [ok,msg]=movefile(fullfile(output_dir,'melodic'),backup);
        assert(ok,'CICADA:GroupICAPromotion', ...
            'Cannot preserve old MELODIC directory: %s',msg);
        [ok,msg]=movefile(staging,fullfile(output_dir,'melodic'));
        if ~ok
            movefile(backup,fullfile(output_dir,'melodic'));
            error('CICADA:GroupICAPromotion', ...
                'Cannot publish completed MELODIC directory: %s',msg);
        end
        fprintf('Group ICA: prior MELODIC preserved at %s\n',backup);
    end
    save(icaInputsFile,'GroupICAInputs','-v7');
else
    fprintf('Group ICA: reusing producer-verified MELODIC output.\n');
end

Group_QC.Provenance.GroupMELODIC=struct( ...
    'RequestedRedo',redo_melodic, ...
    'CommandInvokedThisRun',group_melodic_invoked, ...
    'ExistingOutputUsedWithoutRerun',~group_melodic_invoked, ...
    'OutputExistsAfterDecision',isfile(existingICA), ...
    'InputImageList',fullfile(output_dir,'image_names.txt'), ...
    'InputImageCount',numel(data_files), ...
    'OutputICMap',existingICA, ...
    'Command',Group_ICA_command, ...
    'InputManifest',fullfile(output_dir,'group_ica_input_manifest.mat'), ...
    'InputManifestSHA256',GroupICAInputs.FrozenManifestSHA256, ...
    'Status','complete');

% create ICprobabilities combined in melodic folder (good for making masks
% later at 100% probability, for example).
% first get to qc folder in bash
probmaps=dir(fullfile(output_dir,'melodic','stats','probmap_*'));
probmaps=probmaps(~[probmaps.isdir]);
assert(~isempty(probmaps),'CICADA:GroupICAProbmapsMissing', ...
    'MELODIC returned no probabilistic IC maps.');
probIds=NaN(numel(probmaps),1);
for k=1:numel(probmaps)
    tok=regexp(probmaps(k).name,'^probmap_([0-9]+)(?:\.nii(?:\.gz)?)?$', ...
        'tokens','once');
    assert(~isempty(tok),'CICADA:GroupICAProbmapNaming', ...
        'Unexpected MELODIC probability map: %s',probmaps(k).name);
    probIds(k)=str2double(tok{1});
end
assert(numel(unique(probIds))==numel(probIds), ...
    'CICADA:GroupICAProbmapNaming','Duplicate MELODIC probability-map numbers.');
[~,order]=sort(probIds);
probmaps=probmaps(order);
probmapnames=arrayfun(@(d)['"',fullfile(d.folder,d.name),'"'], ...
    probmaps,'UniformOutput',false);
command=['fslmerge -t "',fullfile(output_dir,'melodic','ICprobabilities.nii.gz'), ...
    '" ',strjoin(probmapnames,' ')];
[status,msg]=call_fsl(command);
assert(status==0 && isfile(fullfile(output_dir,'melodic','ICprobabilities.nii.gz')), ...
    'CICADA:GroupICAProbmapMerge','MELODIC probability map merge failed: %s', ...
    char(string(msg)));

% And load this now, 4th dimension is the ICs
IC_probs = niftiread('./melodic/ICprobabilities.nii.gz');
IC_probs_info = niftiinfo('./melodic/ICprobabilities.nii.gz');
IC_probs_mask = logical(IC_probs > 0.99); % keeps only very best overlap

% grab melodic file too - can be good for later images
IC_mel = niftiread('./melodic/melodic_IC.nii.gz');
IC_mel_info = niftiinfo('./melodic/melodic_IC.nii.gz');

% Update headers for 3D images
IC_3D_info = IC_probs_info;
IC_3D_info.ImageSize = IC_3D_info.ImageSize(1:end-1);
IC_3D_info.PixelDimensions = IC_3D_info.PixelDimensions(1:end-1);
IC_3D_info.Datatype = 'single';

% Also go through melodic output and calculate overlap % of IC to each
% network between the 7 networks, which can be useful
networks_combined = niftiread(network_file);
%networks_info = niftiinfo(network_file);

% Break it up into the 7 networks in the 4th dimension
networks = zeros([size(networks_combined),7]);
for i1 = 1:7
    networks(:,:,:,i1) = logical(networks_combined == i1);
end

Group_QC.networks = networks;
Group_QC.IC_probs_mask = IC_probs_mask; % 99% mask
Group_QC.data_files = data_files;
network_names = {'Visual', 'Sensorimotor', 'Dorsal Attention', 'Salience', 'Executive', 'Default', 'Subcortical'};
IC_assignment_table = assign_ICs_to_networks_clust(networks, IC_probs_mask, network_names);

% Also just write out the melodic ICs that are maintained overall!
kept_ICs_mel = IC_mel(:,:,:, IC_assignment_table.IC_Index);
IC_mel_info.Datatype = 'single';
IC_mel_info.ImageSize = [IC_mel_info.ImageSize(1:end-1), length(IC_assignment_table.IC_Index)];
niftiwrite(cast(kept_ICs_mel, 'single'), 'IC_mel_networks', IC_mel_info, 'Compressed', true)

% record table
writetable(IC_assignment_table, 'IC_assignment_table.csv', 'Delimiter',',')

networks_IC_probs = IC_probs(:,:,:,IC_assignment_table.IC_Index);
niftiwrite(cast(networks_IC_probs, 'single'), 'IC_probs_networks', IC_mel_info, 'Compressed', true) % max of probability files for related networks


% make files for masking each network and maximum z score too
networks_IC_probs_mask = zeros(size(networks));
networks_IC_mel_max = zeros(size(networks));
for i1 = 1:max(IC_assignment_table.Assigned_Network)

    curr_network_ICs = IC_assignment_table.IC_Index(IC_assignment_table.Assigned_Network == i1);

    % writeout IC prob network file:
    networks_IC_probs_mask(:,:,:,i1) = max(IC_probs(:,:,:, curr_network_ICs),[], 4);

    % write out melodic max version, a solid reference
    curr_network_IC_mel = IC_mel(:,:,:, curr_network_ICs);
    [~, max_pos_abs_z] = max(abs(curr_network_IC_mel),[],4, 'linear');
    networks_IC_mel_max(:,:,:,i1) = curr_network_IC_mel(max_pos_abs_z); % will follow the sign now
end

IC_3D_info = IC_probs_info;
IC_3D_info.Datatype = 'single';
IC_3D_info.ImageSize = [IC_probs_info.ImageSize(1:end-1), size(networks,4)];

niftiwrite(cast(networks_IC_probs_mask, 'single'), 'IC_mask_networks', IC_3D_info, 'Compressed', true) % mask of max 99%+ probability for related networks
niftiwrite(cast(networks_IC_mel_max, 'single'), 'IC_mel_networks_zmax', IC_3D_info, 'Compressed', true) % maximum (positive or negative) z values for ICs in network

% OK, and then we can also just sort group IC from most to least gray
% matter
% Grab DVARS and FD though so you can easily measure correlations too
% Keep QC metadata aligned with retained MELODIC images.
kept_qc_table = group_qc_table(logical(image_keep(:)), :);

assert(height(kept_qc_table) == numel(data_files), ...
    'Retained subject metadata and image counts do not match.');

subj_func_files = data_files;
DVARS_all = {};
FD_all = {};
notGM_all = {};
for i1 = 1:length(data_files)
    curr_subj_home = fullfile(cicada_home, ...
        kept_qc_table.subject{i1}, ...
        kept_qc_table.session{i1}, ...
        kept_qc_table.task{i1});

    % grab notGM mask
    curr_notGM_mask = [curr_subj_home, '/region_masks/NotGM_mask.nii.gz'];
    notGM_all{end+1} = curr_notGM_mask;

    if exist([curr_subj_home, '/confounds_timeseries.tsv'], 'file') ~= 0
        confound_place = [curr_subj_home, '/confounds_timeseries.tsv'];
        % if it is a .tsv, then it should be tab delimited.
        allconfounds = readtable(confound_place, 'FileType', 'text', 'Delimiter', '\t');
    elseif exist([curr_subj_home, '/confounds_timeseries.csv'], 'file') ~= 0
        confound_place = [curr_subj_home, '/confounds_timeseries.csv'];
        % matlab can natively read csv no problem. CSV is probably better.
        allconfounds = readtable(confound_place);
    else
        fprintf('ERROR: Cannot find confounds_timeseries as either csv or tsv?\n')
        return;
    end
    curr_DVARS = table2array(allconfounds(:,{'dvars'}));
    curr_FD = table2array(allconfounds(:,{'framewise_displacement'}));

    DVARS_all{end+1} = curr_DVARS;
    FD_all{end+1} = curr_FD;

    %% grab HRF information:
    mat_file = [curr_subj_home, '/ic_auto_selection/DecisionVariables_Auto.mat'];
    S = load(mat_file);

    if isfield(S.Data, 'HRF_task')
        hrf_general_power = S.Data.HRF_general.hrf_power_interp_norm;
        hrf_task_power = S.Data.HRF_task.hrf_power_norm;
        hrf_conditions = S.Data.Task.hrf_conditions;
    else
        hrf_general_power = S.Data.HRF_general.hrf_power_interp_norm;
        hrf_task_power = [];
        hrf_conditions = [];
    end
end

% Now output general group IC results with information that can be helpful
% in deciding if true signal or not. (Power spectra, GM overlap, timeseries
% correlations)
% make sure to test with task data too
T_results = rank_ICs_by_group_NSP(output_dir, IC_mel, group_funcmask_file, subj_func_files, notGM_all, tr, FD_all, DVARS_all, hrf_general_power, hrf_task_power, hrf_conditions);

writetable(T_results, 'group_ic_auto_selection.csv', 'Delimiter', ',')



%% Finalize and save GroupCICADA provenance
Group_QC.Provenance.CompletedAtLocal = char(datetime( ...
    "now", "Format", "yyyyMMdd'T'HHmmss"));
Group_QC.Provenance.Outputs = struct( ...
    'GroupQCMAT', fullfile(output_dir, 'group_qc.mat'), ...
    'GroupQCTable', fullfile(output_dir, 'group_qc_table.csv'), ...
    'GroupICAInputList', fullfile(output_dir, 'image_names.txt'));
% Retain the same full Group QC output schema as the prior combined driver.
Group_Review_Context=cicada_group_make_review_context(Group_QC);
save('group_qc.mat', 'Group_QC', 'T_results', 'Group_Review_Context');
provenance_json_text=jsonencode(Group_QC.Provenance);
provenance_json_file=fullfile(output_dir,'group_qc_provenance.json');
[fid,msg]=fopen(provenance_json_file,'w');
assert(fid>=0,'CICADA:GroupICAProvenanceWrite', ...
    'Cannot write Group provenance JSON: %s',msg);
written=fprintf(fid,'%s\n',provenance_json_text);
closed=fclose(fid);
assert(written>0 && closed==0,'CICADA:GroupICAProvenanceWrite', ...
    'Failed to write Group provenance JSON.');
R=struct('GroupDir',output_dir,'FrozenSelectionVerified',true, ...
    'SelectedCount',numel(data_files), ...
    'MelodicInvoked',group_melodic_invoked, ...
    'InputManifestSHA256',GroupICAInputs.FrozenManifestSHA256, ...
    'OutputICMap',existingICA);
% Refresh saved Methods after final ICA provenance is persisted.
% No duplicate dashboard/attention generation at this stage.
cicada_group_methods_export_v01(struct('GroupDir',output_dir, ...
    'WriteFigure',false,'WriteAttention',false));
fprintf('Group ICA complete: %d selected scans.\n',numel(data_files));
end
