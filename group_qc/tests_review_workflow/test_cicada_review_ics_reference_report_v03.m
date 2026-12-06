function test_cicada_review_ics_reference_report_v03()
% TEST_CICADA_REVIEW_ICS_REFERENCE_REPORT_V03
% Self-contained synthetic test: no FSLeyes and no real CICADA data.
% Requires the proposed cicada_review_ics.m patch on MATLAB path.
base=tempname(tempdir);
[ok,msg]=mkdir(base);
assert(ok,'%s',msg);
cleanup=onCleanup(@() local_remove(base)); %#ok<NASGU>
taskDir=fullfile(base,'sub-001','ses-01','rest');
mel=fullfile(taskDir,'melodic');
autoDir=fullfile(taskDir,'ic_auto_selection');
manualDir=fullfile(taskDir,'ic_manual_selection');
mkdir(mel);mkdir(autoDir);mkdir(manualDir);
% These are stand-ins: LaunchViewer=false never opens or parses NIfTI.
local_touch(fullfile(mel,'melodic_IC.nii'));
local_touch(fullfile(mel,'melodic_FTmix'));
% MELODIC uses an extensionless filename; writematrix may append .txt.
% Write to the exact path the production reader expects.
mixFile=fullfile(mel,'melodic_mix');
local_write(mixFile,sprintf('1 2 3\n4 5 6\n7 8 9'));
assert(isfile(mixFile),'Synthetic fixture did not create melodic_mix.');
A=table([3;1;2],[0;1;0],[0.3;0.1;0.2], ...
    'VariableNames',{'PotentialICs','SignalLabel','SyntheticEvidence'});
writetable(A,fullfile(autoDir,'IC_auto_checker.csv'));
autoNoise=fullfile(autoDir,'auto_noise_dist_ICs.csv');
local_write(autoNoise,'2,3');
opts={'InspectionOnly',true,'OpenCSV',false,'OpenReferenceCSV',false, ...
    'LaunchViewer',false,'Anatomy','none','Layout','auto'};

% Auto applied: opening viewer must never create a Manual checker/review files.
I=cicada_review_ics(taskDir,opts{:}, ...
    'SelectedSource','Auto','GroupSelectionFile',autoNoise);
assert(I.inspectionOnly && strcmp(I.selectedSource,'auto'));
assert(I.numberChangedFromAuto==0 && ~I.createdManualCsv);
assert(isfile(I.labelsFile) && isfile(I.startupScript));
startup=fileread(I.startupScript);
assert(contains(startup,'MelodicClassificationPanel') && ...
    contains(startup,'ortho.togglePanel(MelodicClassificationPanel') && ...
    contains(startup,'volume_labels.clearLabels(idx)') && ...
    contains(startup,'ortho.isPanelOpen(MelodicClassificationPanel)') && ...
    contains(startup,'preloaded and verified'), ...
    'Inspection startup script lacks automatic orthographic label panel.');
assert(isfile(I.referenceCsv));
assert(~I.referenceCsvOpenRequested);
assert(contains(char(I.referenceCsv),'INSPECTION_REFERENCE.csv'));
assert(~startsWith(string(I.referenceCsv),string(taskDir)));
assert(~startsWith(string(I.workingDirectory),string(taskDir)));
assert(~isfile(fullfile(autoDir,'IC_manual_checker.csv')));
assert(~isfolder(fullfile(autoDir,'cicada_review')));
T=readtable(I.queueCsv);
assert(isequal(double(T.SignalLabel),[0;1;0]));
assert(all(~T.DiffersFromAuto));
assert(isequal(string(T.CICADA_GroupClass),["Noise";"Signal";"Noise"]));
assert(isequal(string(T.CICADA_AutoClass),["Noise";"Signal";"Noise"]));
assert(all(string(T.CICADA_GroupSource)=="auto"));
assert(isequal(double(T.SyntheticEvidence),[0.3;0.1;0.2]));
assert(isequal(T.Properties.VariableNames(1:7), ...
    {'ReviewRank','PotentialICs','CICADA_GroupClass', ...
    'CICADA_AutoClass','DiffersFromAuto','CICADA_GroupSource', ...
    'SignalLabel'}));

% A stray, unapproved working Manual checker must not change Auto inspection.
Draft=A;Draft.SignalLabel(:)=0;
writetable(Draft,fullfile(autoDir,'IC_manual_checker.csv'));
J=cicada_review_ics(taskDir,opts{:}, ...
    'SelectedSource','Auto','GroupSelectionFile',autoNoise);
assert(J.numberChangedFromAuto==0);
JV=readtable(J.queueCsv);
assert(isequal(double(JV.SignalLabel),[0;1;0]));

% Applied Manual: ONLY the producer-selected Manual checker is read.
M=A;M.SignalLabel(1)=1; % IC3 changed from noise to signal.
writetable(M,fullfile(manualDir,'IC_manual_checker.csv'));
manualNoise=fullfile(manualDir,'manual_noise_dist_ICs.csv');
local_write(manualNoise,'2');
K=cicada_review_ics(taskDir,opts{:}, ...
    'SelectedSource','Manual','GroupSelectionFile',manualNoise);
assert(K.numberChangedFromAuto==1 && strcmp(K.selectedSource,'manual'));
U=readtable(K.queueCsv);
assert(isequal(double(U.SignalLabel),[1;1;0]));
assert(isequal(logical(U.DiffersFromAuto),[true;false;false]));
assert(isequal(string(U.CICADA_GroupClass),["Signal";"Signal";"Noise"]));
assert(isequal(string(U.CICADA_AutoClass),["Noise";"Signal";"Noise"]));
assert(all(string(U.CICADA_GroupSource)=="manual"));
assert(isequal(double(U.SyntheticEvidence),[0.3;0.1;0.2]));
assert(~isfolder(fullfile(autoDir,'cicada_review')));

% Mismatched producer noise list must fail closed, before FSLeyes launch.
local_write(manualNoise,'2,3');
failed=false;
try
    cicada_review_ics(taskDir,opts{:}, ...
        'SelectedSource','Manual','GroupSelectionFile',manualNoise);
catch ME
    failed=contains(ME.message,'disagrees');
end
assert(failed,'Inconsistent Group/manual classifications were not rejected.');

% Label import is forbidden in inspection-only mode.
failed=false;
try
    cicada_review_ics(taskDir,opts{:}, ...
        'SelectedSource','Auto','GroupSelectionFile',autoNoise, ...
        'ImportFSLeyesLabels',autoNoise);
catch ME
    failed=contains(ME.message,'cannot import');
end
assert(failed,'Inspection-only label import was not rejected.');

% The reference-opening switch must not be available in editable mode.
failed=false;
try
    cicada_review_ics(taskDir,'OpenReferenceCSV',true, ...
        'LaunchViewer',false,'OpenCSV',false);
catch ME
    failed=contains(ME.message,'only for InspectionOnly');
end
assert(failed,'Reference-opening switch escaped inspection-only guard.');

% A report is found and returned, without opening a browser in this test.
rep=fullfile(mel,'report');
mkdir(rep);
local_write(fullfile(rep,'00index.html'),'<html>synthetic</html>');
W=cicada_review_ics(taskDir,opts{:}, ...
    'SelectedSource','Auto','GroupSelectionFile',autoNoise);
assert(endsWith(string(W.report),'00index.html'));
assert(isfile(W.referenceCsv));

% Staged viewer receives the external workspace; ordinary inspection does not.
stage=fullfile(base,'external_stage'); mkdir(stage);
local_write(fullfile(stage,'stage_manifest.json'),'{}');
V=cicada_review_ics(taskDir,opts{:},'SelectedSource','Auto', ...
    'GroupSelectionFile',autoNoise,'StagingSession',true, ...
    'StageExportDirectory',stage);
assert(V.stagingSession && strcmp(V.stageExportDirectory, ...
    string(char(java.io.File(stage).getCanonicalPath()))));
assert(contains(fileread(V.startupScript),'cicada_install_stage_save(image, ortho)'));
assert(contains(fileread(V.startupScript),'CICADA_FSLeyes_export.txt'));
assert(contains(fileread(V.startupScript),'Save staged labels and close'));
assert(contains(fileread(V.startupScript),'available_finish_shortcut'));
assert(contains(fileread(V.startupScript),'wx.CallAfter(frame.Close)'));
assert(strlength(I.stageExportDirectory)==0);
assert(~isfile(fullfile(stage,'CICADA_FSLeyes_export.txt')));
local_remove(V.workingDirectory);
fprintf('PASS: stage-aware native export destination and read-only inspection isolation.\n');

% Synthetic fixture should not create an authoritative review log.
assert(isempty(dir(fullfile(base,'**','*review_log*'))));
local_remove(I.workingDirectory);
local_remove(J.workingDirectory);
local_remove(K.workingDirectory);
local_remove(W.workingDirectory);
fprintf('PASS: Group reference labels/evidence/report, draft isolation, and guardrails.\n');
end

function local_touch(p)
fid=fopen(p,'w');assert(fid>=0);fclose(fid);
end
function local_write(p,value)
fid=fopen(p,'w');assert(fid>=0);fprintf(fid,'%s\n',value);fclose(fid);
end
function local_remove(p)
if isfolder(p),rmdir(p,'s');end
end
