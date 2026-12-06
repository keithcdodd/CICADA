function info = cicada_review_ics(taskDir, varargin)
% CICADA_REVIEW_ICS  Orthographic spatial review with native MELODIC plots.
%
% First launch:
%   cicada_review_ics(taskDir)
%   cicada_review_ics(taskDir, 'Anatomy', '/registered/anatomy.nii.gz')
%
% Primary classification workflow: edit IC_manual_checker.csv.
% Layout='auto' uses CICADA/templates/cicada_review.txt, when bundled;
% otherwise a personal FSLeyes layout or the default orthographic view.
% CICADA reads the bundled layout in FSLeyes itself, without installing it
% into the user's settings. 'Layout','melodic' still selects MELODIC mode.
% If exporting labels from FSLeyes, save to a new file before explicitly
% importing with 'ImportFSLeyesLabels' (this backs up the manual CSV).
%
% FSLeyes review shortcuts (when enabled): Ctrl+Shift+Right/Left or N/P to move
% forward/backward through the exact original CICADA PotentialICs order.
% Staged sessions may also offer a save-and-close menu shortcut, only if
% exposed native accelerators do not conflict. All shortcuts are best-effort,
% dependent on FSLeyes/wxPython version. Native label saving remains available.
%
% FSLeyes primarily displays maps and plots; IC_manual_checker.csv is the
% canonical manual decision file. Labels in FSLeyes are optional snapshots.
% ONLY the explicit ImportFSLeyesLabels action changes SignalLabel in
% IC_manual_checker.csv. No existing CICADA denoising code is changed.
% Never overwrites IC_auto_checker.csv. Creates a dated backup of an existing
% IC_manual_checker.csv before importing labels from FSLeyes.
%
% Default: bundled CICADA/templates/cicada_review.txt, when available;
% otherwise normal three-plane default or saved personal layout.
% The saved layout is applied as one FSLeyes operation, not built panel-by-panel.
% Uses session-level anatfol/anatfile.nii.gz when present; anatomical images
% must be aligned with the MELODIC IC image.
% FSLeyes auto-display handles positive and negative colour maps (~3-10
% initial range for IC maps with suitable amplitudes). This is visual only.
% MATLAB R2019b+ recommended. macOS/Linux; Windows launch unsupported.

if nargin < 1 || isempty(taskDir)
    taskDir = uigetdir(pwd, 'Select CICADA scan/task output folder');
    if isequal(taskDir, 0)
        info = struct('cancelled', true);
        return;
    end
end

taskDir = char(taskDir);
if ~isfolder(taskDir)
    error('CICADA:ReviewICs:TaskDir', 'Folder not found: %s', taskDir);
end

p = inputParser;
p.FunctionName = mfilename;
addParameter(p, 'Anatomy', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'OpenReport', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'OpenCSV', true, @(x) islogical(x) && isscalar(x));
% Open a transient Group-selected reference CSV, never a working Manual checker.
addParameter(p, 'OpenReferenceCSV', false, @(x) islogical(x) && isscalar(x));
% A staged review uses the same no-derivative-write viewer as inspection,
% but may export classifications to an external staging file.
addParameter(p, 'StagingSession', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'StageExportDirectory', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'FSLeyesCommand', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'ReviewShortcuts', true, @(x) islogical(x) && isscalar(x));
addParameter(p, 'Layout', 'auto', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'ImportFSLeyesLabels', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
% Inspection-only creates NO Manual checker and NO files in scan derivatives.
% SelectedSource is the Group-selected Auto/Manual stage (not a draft).
addParameter(p, 'InspectionOnly', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'SelectedSource', 'Auto', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'GroupSelectionFile', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'LaunchViewer', true, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;
assert(~opts.StagingSession || opts.InspectionOnly, ...
    'StagingSession requires the derivative-read-only InspectionOnly mode.');
exportDir = char(opts.StageExportDirectory);
if ~isempty(exportDir)
    assert(opts.StagingSession && opts.InspectionOnly && isfolder(exportDir), ...
        'StageExportDirectory requires an existing staged inspection workspace.');
    exportDir = char(java.io.File(exportDir).getCanonicalPath());
    taskCanonical = char(java.io.File(taskDir).getCanonicalPath());
    assert(~strcmp(exportDir,taskCanonical) && ...
        ~startsWith(exportDir,[taskCanonical,filesep]) && ...
        isfile(fullfile(exportDir,'stage_manifest.json')), ...
        'Stage export must be in the external review workspace.');
end
assert(opts.InspectionOnly || ~opts.OpenReferenceCSV, ...
    'OpenReferenceCSV is available only for InspectionOnly sessions.');
if opts.InspectionOnly
    assert(isempty(char(opts.ImportFSLeyesLabels)), ...
        'InspectionOnly cannot import classifications or modify a Manual checker.');
    assert(ismember(lower(char(opts.SelectedSource)),{'auto','manual'}), ...
        'InspectionOnly requires SelectedSource=Auto or Manual.');
    assert(~opts.OpenCSV, ...
        'InspectionOnly never opens the editable Manual checker CSV. Use OpenCSV=false.');
end
layout = char(opts.Layout);
bundledLayout = '';
if strcmpi(layout, 'auto')
    % Source is CICADA/helper_functions/cicada_review_ics.m; the layout is
    % kept once in CICADA/templates, not copied into task folders.
    helperDir = fileparts(mfilename('fullpath'));
    templateFile = fullfile(fileparts(helperDir), 'templates', 'cicada_review.txt');
    if isfile(templateFile)
        % FSLeyes can apply a serialized layout directly from -r Python.
        % This also works when older FSLeyes versions use config.pkl.
        scene = 'default';
        bundledLayout = templateFile;
    else
        savedLayout = fullfile(getenv('HOME'), '.fsleyes', 'layouts', 'cicada_review.txt');
        if isfile(savedLayout)
            scene = 'cicada_review';
        else
            scene = 'default';  % No lightbox fallback.
        end
    end
elseif strcmpi(layout, 'ortho')
    scene = 'default';
else
    % Accept a user-chosen layout name, including built-in melodic.
    scene = layout;
end
if isempty(scene) || ~isempty(regexp(scene, '[^A-Za-z0-9_\-]', 'once'))
    error('CICADA:ReviewICs:Layout', ...
        'Layout name must contain only letters, digits, hyphens, or underscores.');
end

% Find the existing MELODIC folder without renaming or modifying it.
if isfolder(fullfile(taskDir, 'melodic'))
    melDir = fullfile(taskDir, 'melodic');
else
    melDir = taskDir;
    taskDir = fileparts(taskDir);
end

icPath = fullfile(melDir, 'melodic_IC.nii.gz');
if ~isfile(icPath)
    icPath = fullfile(melDir, 'melodic_IC.nii');
end
mixPath = fullfile(melDir, 'melodic_mix');
required = {icPath, mixPath, fullfile(melDir, 'melodic_FTmix')};
for i = 1:numel(required)
    if ~isfile(required{i})
        error('CICADA:ReviewICs:MissingMelodic', ...
            'Missing MELODIC file: %s', required{i});
    end
end

% IC_auto_checker.csv is already ordered by CICADA's ranking algorithm.
selectionDir = fullfile(taskDir, 'ic_auto_selection');
autoCsv = fullfile(selectionDir, 'IC_auto_checker.csv');
manualCsv = fullfile(selectionDir, 'IC_manual_checker.csv');
if ~isfile(autoCsv)
    error('CICADA:ReviewICs:MissingAuto', 'Not found: %s', autoCsv);
end

autoTable = readtable(autoCsv, 'TextType', 'string');
localCheckColumns(autoTable);
ids = localToNumbers(autoTable.PotentialICs);
autoLabels = localToNumbers(autoTable.SignalLabel);
nICs = size(readmatrix(mixPath), 2);
localValidateIDs(ids, autoLabels, nICs, autoCsv);

% Import is an EXPLICIT separate action to protect classifications.
importPath = char(opts.ImportFSLeyesLabels);
if ~isempty(importPath)
    [nChanged, backup] = localImport(importPath, manualCsv, autoTable, nICs);
    fprintf('Imported FSLeyes labels: %d changed vs. automatic CICADA.\n', nChanged);
    if ~isempty(backup)
        fprintf('Previous manual CSV backed up to: %s\n', backup);
    end
    fprintf('Updated manual CSV: %s\n', manualCsv);
    info = struct('cancelled', false, 'imported', true, ...
        'manualCsv', manualCsv, 'changedFromAuto', nChanged, 'backup', backup);
    return;
end

% Inspection-only uses the exact Group-selected classification and stages
% viewer support files OUTSIDE all CICADA subject and Group output folders.
% Normal edit mode intentionally retains existing historical behavior here;
% the separate transactional review-workspace refactor is a later change.
createdManual = false;
inspectionSource = '';
if opts.InspectionOnly
    inspectionSource = lower(char(opts.SelectedSource));
    selectedCsv = autoCsv;
    if strcmp(inspectionSource,'manual')
        selectedCsv = fullfile(taskDir,'ic_manual_selection','IC_manual_checker.csv');
    end
    assert(isfile(selectedCsv), ...
        'Group-selected %s IC checker is missing: %s',inspectionSource,selectedCsv);
    selectedTable = readtable(selectedCsv,'TextType','string');
    localCheckColumns(selectedTable);
    selectedIDs = localToNumbers(selectedTable.PotentialICs);
    selectedLabels = localToNumbers(selectedTable.SignalLabel);
    localValidateIDs(selectedIDs,selectedLabels,nICs,selectedCsv);
    [tf,location] = ismember(ids,selectedIDs);
    assert(all(tf),'Selected checker does not contain every Auto IC.');
    labelsInRankOrder = selectedLabels(location);
    labelsByIDVerify = zeros(nICs,1);
    labelsByIDVerify(ids)=labelsInRankOrder;
    groupSelectionFile = char(opts.GroupSelectionFile);
    % For a Group dashboard, use producer-selected noise ICs, not a working
    % IC_manual_checker.csv that might have unapproved changes.
    assert(~isempty(groupSelectionFile) && isfile(groupSelectionFile), ...
        ['InspectionOnly requires an existing producer-selected Group ', ...
         'IC-selection file for classification verification.']);
    expectedName='auto_noise_dist_ICs.csv';
    if strcmp(inspectionSource,'manual')
        expectedName='manual_noise_dist_ICs.csv';
    end
    [~,selectedName,selectedExt]=fileparts(groupSelectionFile);
    assert(strcmp([selectedName,selectedExt],expectedName), ...
        'Group provenance selected %s, but requested source is %s.', ...
        [selectedName,selectedExt],inspectionSource);
    declaredNoise = localReadNoiseIDs(groupSelectionFile,nICs);
    actualNoise = find(labelsByIDVerify==0);
    assert(isequal(declaredNoise(:),actualNoise(:)), ...
        'Producer-selected noise IC list disagrees with %s checker.',inspectionSource);
    % Only transient viewer files; opening a scan must never be a review.
    reviewDir = tempname(tempdir);
    [ok,msg]=mkdir(reviewDir);
    assert(ok,'Could not create temporary inspection session: %s',msg);
else
    if ~isfile(manualCsv)
        [ok, msg] = copyfile(autoCsv, manualCsv);
        if ~ok
            error('CICADA:ReviewICs:Copy', 'Failed to create manual CSV: %s', msg);
        end
        createdManual = true;
    end
    manualTable = readtable(manualCsv, 'TextType', 'string');
    localCheckColumns(manualTable);
    manualIDs = localToNumbers(manualTable.PotentialICs);
    manualLabels = localToNumbers(manualTable.SignalLabel);
    localValidateIDs(manualIDs, manualLabels, nICs, manualCsv);
    [tf, location] = ismember(ids, manualIDs);
    if ~all(tf)
        error('CICADA:ReviewICs:IDMismatch', ...
            'Manual CSV contains different component IDs from the automatic CSV.');
    end
    labelsInRankOrder = manualLabels(location);
    reviewDir = fullfile(selectionDir, 'cicada_review');
    if ~isfolder(reviewDir), mkdir(reviewDir); end
end
queueCsv = fullfile(reviewDir, 'CICADA_review_order.csv');
if opts.InspectionOnly
    queueCsv = fullfile(reviewDir, ...
        'CICADA_GROUP_SELECTED_INSPECTION_REFERENCE.csv');
end
labelsTxt = fullfile(reviewDir, 'CICADA_initial_fsleyes_labels.txt');
startupPy = fullfile(reviewDir, 'CICADA_fsleyes_startup.py');
% Preserve the auto ranking/evidence and make applied changes visible.
queue = [table((1:nICs)', 'VariableNames', {'ReviewRank'}), autoTable];
queue.AutoSignalLabel = autoLabels;
queue.SignalLabel = labelsInRankOrder;
queue.DiffersFromAuto = labelsInRankOrder ~= autoLabels;
if opts.InspectionOnly
    % Human-readable labels alongside CICADA's full Auto assessment columns.
    % SignalLabel is the verified GROUP-SELECTED label, not an unapproved
    % working Manual draft. The reference table is never read back for edits.
    queue.CICADA_GroupClass = repmat("Noise", nICs, 1);
    queue.CICADA_GroupClass(labelsInRankOrder==1) = "Signal";
    queue.CICADA_AutoClass = repmat("Noise", nICs, 1);
    queue.CICADA_AutoClass(autoLabels==1) = "Signal";
    queue.CICADA_GroupSource = repmat(string(inspectionSource), nICs, 1);
    queue = movevars(queue, ...
        {'CICADA_GroupClass','CICADA_AutoClass', ...
         'DiffersFromAuto','CICADA_GroupSource'}, ...
        'After','PotentialICs');
end
writetable(queue,queueCsv);

% FIX/Melview-compatible labels, indexed by ORIGINAL MELODIC IC number.
% These files are regenerated snapshots, never destinations for manual saves.
labelsByID = zeros(nICs, 1);
labelsByID(ids) = labelsInRankOrder;
localWriteFSLeyesLabels(labelsTxt, melDir, labelsByID);
[anatomy, anatomySource] = localFindAnatomy(taskDir, melDir, icPath, char(opts.Anatomy));
localWriteStartupScript(startupPy, labelsByID, ids, ...
    opts.ReviewShortcuts, anatomy, icPath, bundledLayout, ...
    opts.InspectionOnly, opts.StagingSession, exportDir);

% FSLeyes launch: orthographic view by default; optional legacy MELODIC layout.
fsleyes = char(opts.FSLeyesCommand);
if isempty(fsleyes)
    [status, ~] = system('command -v fsleyes >/dev/null 2>&1');
    if status == 0
        fsleyes = 'fsleyes';
    else
        candidate = fullfile(getenv('FSLDIR'), 'bin', 'fsleyes');
        if isfile(candidate)
            fsleyes = candidate;
        end
    end
end

launched = false;
if ~opts.LaunchViewer
    % Unit-test and read-only preview option: do not start an external GUI.
elseif isempty(fsleyes)
    warning('CICADA:ReviewICs:FSLeyes', ...
        'FSLeyes not found; pass ''FSLeyesCommand'' with its full path.');
elseif ispc
    warning('CICADA:ReviewICs:Windows', ...
        'FSLeyes launch on Windows is not implemented.');
else
    % FSLeyes loads this saved scene natively. Startup Python never changes
    % the view layout, so failed optional scripting cannot alter the panels.
    args = {localQuote(fsleyes), '-ad', '-s', scene, ...
        '-r', localQuote(startupPy)};
    if ~isempty(anatomy)
        args{end+1} = localQuote(anatomy);
    end
    args{end+1} = localQuote(melDir);
    logfile = fullfile(reviewDir, 'fsleyes_launch.log');
    cmd = [strjoin(args, ' '), ' >', localQuote(logfile), ' 2>&1 &'];
    launched = (system(cmd) == 0);
end

report = '';
candidates = {fullfile(melDir, 'report', '00index.html'), ...
    fullfile(melDir, 'report', 'index.html'), ...
    fullfile(melDir, 'report.html')};
for i = 1:numel(candidates)
    if isfile(candidates{i})
        report = candidates{i};
        break;
    end
end
if opts.OpenReport && ~isempty(report)
    localOpenFile(report);
end
if opts.OpenCSV && ~opts.InspectionOnly && isfile(manualCsv)
    localOpenFile(manualCsv);
end
if opts.OpenReferenceCSV && opts.InspectionOnly
    % OS opens may launch a spreadsheet program, but the source is an
    % ephemeral REFERENCE in tempdir. Edits to it are never applied.
    localOpenFile(queueCsv);
end

fprintf('\nCICADA IC review: %d components\n', nICs);
fprintf('  CICADA priority (first up to 15 ICs): %s\n', ...
    strjoin(arrayfun(@num2str, ids(1:min(15,end))', ...
    'UniformOutput', false), ', '));
fprintf('  Review sequence: %s\n', queueCsv);
fprintf('  Startup labels:  %s\n', labelsTxt);
if opts.InspectionOnly
    fprintf('  Inspection only: applied %s IC classifications; no Manual checker created.\n', ...
        inspectionSource);
    fprintf('  Applied: %d signal / %d noise; %d different vs Auto.\n', ...
        nnz(labelsInRankOrder==1),nnz(labelsInRankOrder==0), ...
        nnz(labelsInRankOrder~=autoLabels));
    changed=ids(labelsInRankOrder~=autoLabels);
    if ~isempty(changed)
        fprintf('  Different IC IDs: %s\n',strjoin(cellstr(string(changed)),', '));
    end
    fprintf('  Classification/evidence REFERENCE CSV: %s\n',queueCsv);
    fprintf('  Reference CSV is not an editable CICADA decision; saving it applies nothing.\n');
    if isempty(report)
        fprintf('  MELODIC HTML report unavailable for this acquisition.\n');
    else
        fprintf('  MELODIC HTML report: %s\n',report);
    end
    fprintf('  Temporary viewing files (not study derivatives): %s\n',reviewDir);
else
    fprintf('  Manual CSV:      %s\n', manualCsv);
end
fprintf('  FSLeyes scene:   %s\n', scene);
fprintf('  Classification panel: requested automatically in the orthographic layout.\n');
if ~isempty(bundledLayout)
    fprintf('  CICADA layout:   %s\n', bundledLayout);
elseif strcmp(scene, 'default')
    fprintf(['  To add the plots once, use View > Time series and\n' ...
        '  View > Power spectrum; save as layout cicada_review.\n']);
end
if isempty(anatomy)
    fprintf('  Background:      MELODIC mean EPI (no anatomical found)\n');
else
    fprintf('  Anatomy:         %s\n', anatomy);
    fprintf('  Anatomy source:  %s\n', anatomySource);
    fprintf('  IMPORTANT: Visually confirm registration to the IC map.\n');
end
if opts.InspectionOnly
    fprintf('  Inspection never records human sign-off or changes labels.\n');
    if opts.StagingSession
        fprintf('  STAGING: edits inside FSLeyes may be EXPORTED to a new file outside derivatives.\n');
    end
elseif createdManual
    fprintf('  Created manual CSV as a copy of the automatic CSV.\n');
else
    fprintf('  Existing manual decisions were preserved and loaded.\n');
end
if opts.ReviewShortcuts
    fprintf('  FSLeyes Ctrl+Shift+Right/Left (or N/P): CICADA next/previous.\n');
    if ~opts.InspectionOnly
        fprintf('  FSLeyes label snapshot is optional; edit the manual CSV as usual.\n');
    end
else
    fprintf('  In FSLeyes, click Load labels and choose the startup labels file.\n');
end
if opts.InspectionOnly
    if opts.StagingSession
        fprintf('  STAGING: export to a NEW file only; no CICADA review decision is authorized yet.\n');
    else
        fprintf('  VIEW-ONLY: no save/import/review decision is authorized.\n');
    end
else
    fprintf(['  The manual CSV is the authoritative classification file.\n' ...
        '  FSLeyes Save labels/ImportFSLeyesLabels remains optional in melodic mode.\n']);
end
fprintf('  IC number is 1-based; FSLeyes volume index is 0-based.\n\n');

info = struct('cancelled', false, 'imported', false, ...
    'taskDir', taskDir, 'melodicDir', melDir, 'autoCsv', autoCsv, ...
    'manualCsv', manualCsv, 'queueCsv', queueCsv, ...
    'labelsFile', labelsTxt, 'startupScript', startupPy, ...
    'reviewOrder', ids(:), 'report', report, ...
    'createdManualCsv', createdManual, 'fsleyesLaunchRequested', launched, ...
    'anatomy', anatomy, 'anatomySource', anatomySource, ...
    'layout', scene, 'bundledLayout', bundledLayout, ...
    'inspectionOnly', logical(opts.InspectionOnly), ...
    'stagingSession', logical(opts.StagingSession), ...
    'stageExportDirectory', string(exportDir), ...
    'selectedSource', inspectionSource, ...
    'workingDirectory', reviewDir, ...
    'referenceCsv', string(queueCsv), ...
    'referenceCsvOpenRequested',logical(opts.OpenReferenceCSV && opts.InspectionOnly), ...
    'numberChangedFromAuto', nnz(labelsInRankOrder~=autoLabels));
end

function localCheckColumns(t)
needed = {'PotentialICs', 'SignalLabel'};
if ~all(ismember(needed, t.Properties.VariableNames))
    error('CICADA:ReviewICs:Columns', ...
        'Expected columns PotentialICs and SignalLabel in the CICADA CSV.');
end
end

function nums = localToNumbers(values)
if isnumeric(values) || islogical(values)
    nums = double(values);
else
    nums = str2double(string(values));
end
nums = nums(:);
end

function localValidateIDs(ids, labels, nICs, path)
if numel(ids) ~= nICs || numel(labels) ~= nICs || ...
        any(~isfinite(ids)) || any(sort(ids(:)) ~= (1:nICs)') || ...
        any(~ismember(labels, [0, 1]))
    error('CICADA:ReviewICs:InvalidCSV', ...
        'Component IDs/SignalLabel must contain exactly 1:%d and binary labels: %s', ...
        nICs, path);
end
end

function ids=localReadNoiseIDs(path,nICs)
% Read the exact producer selected 1-based noise IC list, including empty.
raw=strtrim(fileread(path));
if isempty(raw)
    ids=zeros(0,1);
    return
end
parts=regexp(raw,'[,\s]+','split');
ids=str2double(string(parts(:)));
assert(all(isfinite(ids) & ids==fix(ids) & ids>=1 & ids<=nICs) && ...
    numel(unique(ids))==numel(ids), ...
    'Invalid producer-selected noise IC identifiers: %s',path);
ids=sort(ids(:));
end

function localWriteFSLeyesLabels(filename, melDir, labelsByID)
fid = fopen(filename, 'w');
if fid < 0
    error('CICADA:ReviewICs:Write', 'Cannot create: %s', filename);
end
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', melDir);
bad = find(labelsByID == 0);
for i = 1:numel(labelsByID)
    if labelsByID(i) == 1
        fprintf(fid, '%d, Signal, False\n', i);
    else
        fprintf(fid, '%d, Unclassified noise, True\n', i);
    end
end
names = arrayfun(@num2str, bad, 'UniformOutput', false);
fprintf(fid, '[%s]\n', strjoin(names, ', '));
end

function localWriteStartupScript(filename, labelsByID, orderedIDs, ...
    reviewShortcuts, anatomy, icPath, bundledLayout, inspectionOnly, stagingSession, exportDir)
% Apply the complete saved CICADA layout using FSLeyes' layout API;
% no manual panel-construction code or changes to FSLeyes user settings.
pyLabels = strjoin(arrayfun(@num2str, labelsByID(:)', ...
    'UniformOutput', false), ', ');
pyOrder = strjoin(arrayfun(@num2str, orderedIDs(:)', ...
    'UniformOutput', false), ', ');
lines = {
    'import wx'
    'import os'
    'import traceback'
    ['cicada_labels = [', pyLabels, ']']
    ['cicada_order = [', pyOrder, ']']
    ['cicada_shortcuts = ', localPyBool(reviewShortcuts)]
    ['cicada_anatomy = ', localPyString(anatomy)]
    ['cicada_ic_path = ', localPyString(icPath)]
    ['cicada_layout_path = ', localPyString(bundledLayout)]
    ['cicada_export_dir = ', localPyString(exportDir)]
    'cicada_state = {"index": 0, "tries": 0, "ready": False}'
    ''
    'if cicada_layout_path:'
    '    try:'
    '        from fsleyes import layouts as cicada_fsleyes_layouts'
    '        with open(cicada_layout_path, "r", encoding="utf-8") as f:'
    '            content = f.read()'
    '        title, separator, spec = content.partition("\n")'
    '        if not separator or "fsleyes.views.orthopanel.OrthoPanel" not in spec:'
    '            raise ValueError("Invalid bundled CICADA layout")'
    '        cicada_fsleyes_layouts.applyLayout(frame, "cicada_review", spec.strip())'
    '        print("CICADA: applied bundled layout: %s" % cicada_layout_path, flush=True)'
    '    except Exception as exc:'
    '        print("CICADA: bundled layout failed: %s" % exc, flush=True)'
    '        traceback.print_exc()'
    ''
    'def cicada_install_stage_save(image, ortho):'
    '    if not cicada_export_dir:'
    '        return'
    '    import tempfile'
    '    def save_staged_labels(event, close_after=False):'
    '        tmp = None'
    '        try:'
    '            if ortho.displayCtx.getSelectedOverlay() is not image:'
    '                raise RuntimeError("Select the original CICADA IC overlay first.")'
    '            if image not in overlayList or os.path.realpath(str(image.dataSource)) != os.path.realpath(cicada_ic_path):'
    '                raise RuntimeError("Original CICADA IC overlay is unavailable.")'
    '            if os.path.realpath(cicada_export_dir) != cicada_export_dir or not os.path.isfile(os.path.join(cicada_export_dir, "stage_manifest.json")):'
    '                raise RuntimeError("Review staging directory is missing or redirected.")'
    '            labels = overlayList.getData(image, "VolumeLabels", None)'
    '            if labels is None or labels.numComponents() != len(cicada_labels):'
    '                raise RuntimeError("IC labels do not match the current stage.")'
    '            for i in range(labels.numComponents()):'
    '                values = [v.lower() for v in labels.getLabels(i)]'
    '                if values not in (["signal"], ["unclassified noise"]):'
    '                    raise RuntimeError("IC %d requires one explicit Signal or Noise label." % (i + 1))'
    '            dest = os.path.join(cicada_export_dir, "CICADA_FSLeyes_export.txt")'
    '            if os.path.lexists(dest) and (os.path.islink(dest) or not os.path.isfile(dest)):'
    '                raise RuntimeError("Refusing to replace a redirected or nonregular export.")'
    '            fd, tmp = tempfile.mkstemp(prefix=".cicada_export_", dir=cicada_export_dir)'
    '            os.close(fd)'
    '            labels.save(tmp, dirname=os.path.dirname(cicada_ic_path))'
    '            if not os.path.isfile(tmp) or os.path.getsize(tmp) == 0:'
    '                raise RuntimeError("Native label export is empty.")'
    '            os.replace(tmp, dest)'
    '            tmp = None'
    '            print("CICADA: saved staged labels (NOT approved): %s" % dest, flush=True)'
    '            if close_after:'
    '                wx.CallAfter(frame.Close)'
    '            else:'
    '                status = frame.GetStatusBar()'
    '                if status is not None:'
    '                    status.SetStatusText("CICADA staged labels saved (not approved).")'
    '        except Exception as exc:'
    '            traceback.print_exc()'
    '            wx.MessageBox(str(exc), "CICADA export failed", wx.OK | wx.ICON_ERROR, frame)'
    '        finally:'
    '            if tmp is not None and os.path.isfile(tmp):'
    '                os.remove(tmp)'
    '    bar = frame.GetMenuBar()'
    '    if bar is None:'
    '        raise RuntimeError("FSLeyes menu bar unavailable.")'
    '    def available_finish_shortcut():'
    '        # Prefer ordinary menu accelerators, never replace the frame accelerator table.'
    '        # If discovery or parsing fails, retain the menu without a shortcut.'
    '        if not cicada_shortcuts:'
    '            return ""'
    '        try:'
    '            from fsleyes.profiles import shortcuts'
    '            # GTK has limitations on Shift + non-letter accelerators.'
    '            proposed = "Ctrl+Shift+D" if wx.Platform == "__WXGTK__" else "Ctrl+Shift+Enter"'
    '            def parse(text):'
    '                entry = wx.AcceleratorEntry()'
    '                if not entry.FromString(text):'
    '                    raise ValueError("Unrecognized accelerator: %s" % text)'
    '                return (entry.GetFlags(), entry.GetKeyCode())'
    '            wanted = parse(proposed)'
    '            def menu_keys(menu):'
    '                for item in menu.GetMenuItems():'
    '                    accel = item.GetAccel()'
    '                    if accel is not None:'
    '                        yield (accel.GetFlags(), accel.GetKeyCode())'
    '                    elif "\t" in item.GetItemLabel():'
    '                        yield parse(item.GetItemLabel().split("\t", 1)[1])'
    '                    if item.IsSubMenu():'
    '                        yield from menu_keys(item.GetSubMenu())'
    '            occupied = set()'
    '            for n in range(bar.GetMenuCount()):'
    '                occupied.update(menu_keys(bar.GetMenu(n)))'
    '            for text in shortcuts.actions.values():'
    '                if text:'
    '                    occupied.add(parse(text))'
    '            if wanted in occupied:'
    '                print("CICADA: finish shortcut already in use; leaving it unchanged.", flush=True)'
    '                return ""'
    '            return "\t" + proposed'
    '        except Exception as exc:'
    '            print("CICADA: finish shortcut unavailable: %s; use the menu." % exc, flush=True)'
    '            return ""'
    '    menu = wx.Menu()'
    '    item = menu.Append(wx.ID_ANY, "Save staged labels")'
    '    frame.Bind(wx.EVT_MENU, save_staged_labels, item)'
    '    finish = menu.Append(wx.ID_ANY, "Save staged labels and close" + available_finish_shortcut())'
    '    frame.Bind(wx.EVT_MENU, lambda event: save_staged_labels(event, close_after=True), finish)'
    '    bar.Append(menu, "CICADA")'
    '    print("CICADA: use CICADA > Save staged labels or Save staged labels and close; native Save labels is unchanged.", flush=True)'
    ''
    'def cicada_init():'
    '    if cicada_state["ready"]:'
    '        return'
    '    print("CICADA: open panels: %s" % [type(p).__name__ for p in frame.viewPanels], flush=True)'
    '    image = next((o for o in overlayList if getattr(o, "dataSource", None) and os.path.realpath(str(o.dataSource)) == os.path.realpath(cicada_ic_path)), None)'
    '    if image is None:'
    '        cicada_state["tries"] += 1'
    '        if cicada_state["tries"] < 15:'
    '            wx.CallLater(350, cicada_init)'
    '        else:'
    '            print("CICADA: IC overlay path not matched. Check log.", flush=True)'
    '            print("CICADA: loaded overlays: %s" % [str(getattr(o, "dataSource", None)) for o in overlayList], flush=True)'
    '        return'
    ''
    '    if cicada_anatomy:'
    '        try:'
    '            mean_path = image.getMeanFile()'
    '            for ov in overlayList:'
    '                if ov is not image and getattr(ov, "dataSource", None):'
    '                    if os.path.realpath(str(ov.dataSource)) == os.path.realpath(mean_path):'
    '                        displayCtx.getDisplay(ov).enabled = False'
    '        except Exception as exc:'
    '            print("CICADA: Could not hide MELODIC mean: %s" % exc, flush=True)'
    ''
    '    # Initialize CICADA labels BEFORE opening the FSLeyes control.'
    '    # Otherwise its setup may initialize Unknown labels and leave the'
    '    # grid out of sync with the backing VolumeLabels state.'
    '    try:'
    '        from fsleyes.views.orthopanel import OrthoPanel'
    '        from fsleyes.plugins.controls.melodicclassificationpanel.melodicclassificationpanel import MelodicClassificationPanel'
    '        from fsl.data.volumelabels import VolumeLabels'
    '        ortho = next((p for p in frame.viewPanels if isinstance(p, OrthoPanel)), None)'
    '        if ortho is None:'
    '            raise RuntimeError("CICADA orthographic panel unavailable")'
    '        if len(image.shape) != 4 or image.shape[3] != len(cicada_labels):'
    '            raise RuntimeError("CICADA/FSLeyes IC count mismatch")'
    '        volume_labels = overlayList.getData(image, "VolumeLabels", None)'
    '        if volume_labels is None:'
    '            volume_labels = VolumeLabels(len(cicada_labels))'
    '            overlayList.setData(image, "VolumeLabels", volume_labels)'
    '        elif volume_labels.numComponents() != len(cicada_labels):'
    '            raise RuntimeError("Existing VolumeLabels count mismatch")'
    '        for idx, val in enumerate(cicada_labels):'
    '            volume_labels.clearLabels(idx)'
    '            volume_labels.addLabel(idx, "Signal" if val == 1 else "Unclassified noise")'
    '        for idx, val in enumerate(cicada_labels):'
    '            expected = "Signal" if val == 1 else "Unclassified noise"'
    '            actual = volume_labels.getLabels(idx)'
    '            if len(actual) != 1 or actual[0].lower() != expected.lower():'
    '                raise RuntimeError("Preloaded IC %d label mismatch: %s" % (idx+1, actual))'
    '        # FSLeyes views have their own child DisplayContexts; select the'
    '        # IC image in the actual OrthoPanel, not only the frame context.'
    '        displayCtx.selectOverlay(image)'
    '        ortho.displayCtx.selectOverlay(image)'
    '        if not ortho.isPanelOpen(MelodicClassificationPanel):'
    '            ortho.togglePanel(MelodicClassificationPanel, location=wx.RIGHT)'
    '        if not ortho.isPanelOpen(MelodicClassificationPanel):'
    '            raise RuntimeError("MELODIC classification control failed to open")'
    '        if ortho.displayCtx.getSelectedOverlay() is not image:'
    '            raise RuntimeError("OrthoPanel selected overlay is not melodic_IC")'
    '        # Check once more after the control initializes its grids.'
    '        for idx, val in enumerate(cicada_labels):'
    '            expected = "Signal" if val == 1 else "Unclassified noise"'
    '            actual = volume_labels.getLabels(idx)'
    '            if len(actual) != 1 or actual[0].lower() != expected.lower():'
    '                raise RuntimeError("Post-panel IC %d label mismatch: %s" % (idx+1, actual))'
    '        cicada_state["labels_ready"] = True'
    '        print("CICADA: preloaded and verified %d Signal / %d Noise labels in orthographic panel" % (sum(cicada_labels), len(cicada_labels)-sum(cicada_labels)), flush=True)'
    '    except Exception as exc:'
    '        print("CICADA: automatic classification panel unavailable: %s" % exc, flush=True)'
    '        traceback.print_exc()'
    '        print("CICADA: use Settings > Ortho view > Melodic IC classification and Load labels; do not accept unknown labels", flush=True)'
    ''
    '    if cicada_export_dir and cicada_state.get("labels_ready", False):'
    '        try:'
    '            cicada_install_stage_save(image, ortho)'
    '        except Exception as exc:'
    '            print("CICADA: stage-save menu unavailable: %s; use native Save labels in the stage directory." % exc, flush=True)'
    '            traceback.print_exc()'
    ''
    '    def go_to_rank(rank):'
    '        if not 0 <= rank < len(cicada_order):'
    '            return'
    '        cicada_state["index"] = rank'
    '        ic = cicada_order[rank]'
    '        displayCtx.getOpts(image).volume = ic - 1'
    '        print("CICADA review rank %d/%d: IC %d" % (rank + 1, len(cicada_order), ic), flush=True)'
    ''
    '    if cicada_shortcuts:'
    '        def on_key(evt):'
    '            code = evt.GetKeyCode()'
    '            forward = code in (wx.WXK_RIGHT, ord("N"))'
    '            backward = code in (wx.WXK_LEFT, ord("P"))'
    '            if evt.ControlDown() and evt.ShiftDown() and (forward or backward):'
    '                current_ic = int(displayCtx.getOpts(image).volume) + 1'
    '                current_rank = cicada_order.index(current_ic) if current_ic in cicada_order else cicada_state["index"]'
    '                go_to_rank(current_rank + (1 if forward else -1))'
    '                return'
    '            evt.Skip()'
    '        frame.Bind(wx.EVT_CHAR_HOOK, on_key)'
    '        frame._cicada_review_keyhandler = on_key'
    ''
    '    cicada_state["ready"] = True'
    '    go_to_rank(0)'
    '    print("CICADA: Ready. Edit IC_manual_checker.csv; layout stays unchanged.", flush=True)'
    ''
    'cicada_init()'
};
if stagingSession
    lines=regexprep(lines,'CICADA: Ready\. Edit IC_manual_checker\.csv; layout stays unchanged\.', ...
        'CICADA: STAGING - export FSLeyes labels to separate review workspace; no decision committed.');
elseif inspectionOnly
    lines=regexprep(lines,'CICADA: Ready\. Edit IC_manual_checker\.csv; layout stays unchanged\.', ...
        'CICADA: Inspection only - applied Group classification, do not save.');
end
fid = fopen(filename, 'w');
if fid < 0
    error('CICADA:ReviewICs:Write', 'Cannot create: %s', filename);
end
c = onCleanup(@() fclose(fid));
for i = 1:numel(lines)
    fprintf(fid, '%s\n', lines{i});
end
end

function out = localPyBool(value)
if value
    out = 'True';
else
    out = 'False';
end
end

function out = localPyString(value)
% Python raw string is unsafe for paths ending in a backslash; use repr-like
% single quote escaping, applied to all optional paths and filenames.
value = char(value);
value = strrep(value, '\', '\\');
value = strrep(value, char(39), [char(92), char(39)]);
out = [char(39), value, char(39)];
end

function [anatomy, source] = localFindAnatomy(taskDir, melDir, icPath, requested)
% Prioritize an explicitly supplied image. For the common MNI-preprocessed
% CICADA workflow, check the shared session-level anatfol first, then a
% matching-space TemplateFlow template; fall back to FSL standard if needed. Alignment MUST be visually
% checked before treating the background as an anatomical reference.
anatomy = '';
source = 'none';
if strcmpi(strtrim(requested), 'none')
    source = 'MELODIC mean EPI (requested)';
    return;
elseif ~isempty(requested)
    if ~isfile(requested)
        error('CICADA:ReviewICs:Anatomy', ...
            'Registered anatomical image not found: %s', requested);
    end
    anatomy = requested;
    source = 'user-specified';
    return;
end

% Prefer CICADA's shared anatomical image at the session level, without
% copying an anatomical NIfTI into each task output folder.
sessionAnat = fullfile(fileparts(taskDir), 'anatfol', 'anatfile.nii.gz');
if isfile(sessionAnat)
    anatomy = sessionAnat;
    source = 'CICADA session anatomical';
    return;
end

fslDir = getenv('FSLDIR');
tfDir = getenv('TEMPLATEFLOW_HOME');
homeDir = getenv('HOME');
locs = {fullfile(melDir, 'reg', 'standard.nii.gz')};
labels = {'MELODIC-registered standard'};
if ~isempty(tfDir)
    locs{end+1} = fullfile(tfDir, 'tpl-MNI152NLin2009cAsym', ...
        'tpl-MNI152NLin2009cAsym_res-02_T1w.nii.gz');
    labels{end+1} = 'TemplateFlow MNI152NLin2009cAsym';
end
if ~isempty(homeDir)
    locs{end+1} = fullfile(homeDir, '.cache', 'templateflow', ...
        'tpl-MNI152NLin2009cAsym', ...
        'tpl-MNI152NLin2009cAsym_res-02_T1w.nii.gz');
    labels{end+1} = 'TemplateFlow MNI152NLin2009cAsym';
end
if ~isempty(fslDir)
    locs{end+1} = fullfile(fslDir, 'data', 'standard', ...
        'MNI152_T1_2mm_brain.nii.gz');
    labels{end+1} = 'FSL MNI152 (approximate for MNI2009)';
end
for i = 1:numel(locs)
    if isfile(locs{i})
        anatomy = locs{i};
        source = labels{i};
        break;
    end
end
if isempty(anatomy)
    warning('CICADA:ReviewICs:NoAnatomy', ...
        ['No standard anatomical template was found. Using the MELODIC mean ' ...
         'EPI. Pass ''Anatomy'' with a registered T1 to view actual anatomy.']);
elseif ~strcmp(source, 'MELODIC-registered standard')
    warning('CICADA:ReviewICs:AnatomyAlignment', ...
        ['Selected standard-space template automatically; this is appropriate ' ...
         'ONLY when the IC image is registered to that template. Verify ' ...
         'alignment visually or pass a matching anatomical T1 via ''Anatomy''.']);
end
end

function [nChanged, backup] = localImport(filename, manualCsv, autoTable, nICs)
if ~isfile(filename)
    error('CICADA:ReviewICs:ImportNotFound', ...
        'FSLeyes export file not found: %s', filename);
end
[reviewLabels, seen] = localParseFSLeyesLabels(filename, nICs);
if ~all(seen)
    error('CICADA:ReviewICs:IncompleteImport', ...
        'The FSLeyes export must have an explicit label for every IC.');
end
ids = localToNumbers(autoTable.PotentialICs);
newLabels = reviewLabels(ids);
nChanged = sum(newLabels ~= localToNumbers(autoTable.SignalLabel));
updated = autoTable;
updated.SignalLabel = newLabels;

backup = '';
if isfile(manualCsv)
    backup = [manualCsv, '.backup_', datestr(now, 'yyyymmdd_HHMMSSFFF')];
    [ok, msg] = copyfile(manualCsv, backup);
    if ~ok
        error('CICADA:ReviewICs:Backup', ...
            'Could not back up existing manual CSV: %s', msg);
    end
end
% Write a temp file first, then atomically replace the working manual CSV.
tmp = [tempname(fileparts(manualCsv)), '.csv'];
writetable(updated, tmp);
[ok, msg] = movefile(tmp, manualCsv, 'f');
if ~ok
    error('CICADA:ReviewICs:ImportWrite', ...
        'Could not update manual CSV: %s', msg);
end
end

function [labels, seen] = localParseFSLeyesLabels(filename, nICs)
contents = fileread(filename);
rows = regexp(contents, '\r\n|\n|\r', 'split');
labels = nan(nICs, 1);
seen = false(nICs, 1);
badList = [];
for i = 1:numel(rows)
    line = strtrim(rows{i});
    if isempty(line)
        continue;
    end
    if startsWith(line, '[') && endsWith(line, ']')
        badText = strtrim(line(2:end-1));
        if ~isempty(badText)
            parts = strsplit(badText, ',');
            badList = str2double(strtrim(parts));
            if any(~isfinite(badList))
                error('CICADA:ReviewICs:BadList', ...
                    'FSLeyes bad-component list cannot be parsed.');
            end
        end
        continue;
    end
    match = regexp(line, '^(\d+)\s*,\s*(.+)$', 'tokens', 'once');
    if isempty(match)
        continue; % e.g., the MELODIC directory header
    end
    ic = str2double(match{1});
    if ~isfinite(ic) || ic < 1 || ic > nICs || seen(ic)
        error('CICADA:ReviewICs:ImportIDs', ...
            'Invalid/duplicate IC number in FSLeyes export: %s', line);
    end
    tokens = strtrim(strsplit(match{2}, ','));
    % Drop trailing classifier probability / noise boolean, if present.
    while ~isempty(tokens)
        last = strtrim(tokens{end});
        if any(strcmpi(last, {'True','False'})) || ...
                ~isnan(str2double(last))
            tokens(end) = [];
        else
            break;
        end
    end
    if isempty(tokens)
        error('CICADA:ReviewICs:ImportLabel', ...
            'No IC classification at component %d.', ic);
    end
    if any(strcmpi(tokens, 'Unknown'))
        error('CICADA:ReviewICs:Unknown', ...
            'Component %d is Unknown: classify it before importing.', ic);
    end
    labels(ic) = double(any(strcmpi(tokens, 'Signal')));
    seen(ic) = true;
end
if ~isempty(badList)
    expected = find(labels == 0)';
    if any(badList < 1) || any(badList > nICs) || ...
            numel(unique(badList)) ~= numel(badList) || ...
            ~isequal(sort(badList(:)), sort(expected(:)))
        error('CICADA:ReviewICs:BadListMismatch', ...
            'FSLeyes bad-component list conflicts with individual labels.');
    end
end
end

function quoted = localQuote(str)
q = char(39);
quoted = [q, strrep(char(str), q, [q, char(34), q, char(34), q]), q];
end

function localOpenFile(filename)
if ismac
    command = ['open ', localQuote(filename), ' >/dev/null 2>&1 &'];
elseif isunix
    command = ['xdg-open ', localQuote(filename), ' >/dev/null 2>&1 &'];
else
    try
        winopen(filename);
        return;
    catch
        edit(filename);
        return;
    end
end
if system(command) ~= 0
    warning('CICADA:ReviewICs:Open', 'Could not open: %s', filename);
end
end
