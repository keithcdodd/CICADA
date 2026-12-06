function test_cicada_group_qc_dashboard_shortlist()
% TEST_CICADA_GROUP_QC_DASHBOARD_SHORTLIST
% Synthetic temporary multi-select, linked rings, focus cycling, no writes.
base=tempname;
mkdir(base);
cleaner=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group');mkdir(G);
root=fullfile(base,'subjects');mkdir(root);
subject=["101";"102";"103";"104"];
session=repmat("01",4,1);
task=repmat("rest",4,1);
manually_adjusted=logical([0;1;0;0]);
cicada_outliers=logical([0;0;1;0]);
mean_FD=[0.1;0.4;0.6;0.2];
Percent_FD_gt_point2mm=[5;30;75;15];
FD_GM_mean_abs_corr=[0.03;0.06;0.18;0.04];
DVARS_GM_mean_abs_corr=[0.04;0.09;0.19;0.05];
GM=[0.30;0.32;0.28;0.31];
Smoothing_Retention=[0.81;0.83;0.72;0.80];
T=table(subject,session,task,manually_adjusted,cicada_outliers, ...
    mean_FD,Percent_FD_gt_point2mm,FD_GM_mean_abs_corr, ...
    DVARS_GM_mean_abs_corr,GM,Smoothing_Retention);
Group_QC=struct('final_qc_table',T);
save(fullfile(G,'group_qc.mat'),'Group_QC');

cfg=struct('GroupDir',G,'CicadaRoot',root,'Visible','off');
O=cicada_group_qc_dashboard(cfg);
figCleaner=onCleanup(@()local_close(O.Figure)); %#ok<NASGU>
assert(isempty(O.GetShortlist()) && O.GetSelectedScan()=="");
advance=findall(O.Figure,'Tag','CICADA_AutoAdvanceReview');
start=findall(O.Figure,'Tag','CICADA_StartPendingReview');
assert(isscalar(advance) && advance.Value==0 && strcmp(advance.Enable,'off'));
assert(isscalar(start) && strcmp(start.Enable,'off'), ...
    'Editable batch controls require an explicit review log.');
assert(isa(O.ToggleShortlist,'function_handle') && ...
       isa(O.NextShortlisted,'function_handle') && ...
       isa(O.ClearShortlist,'function_handle'));

keyA="sub-102/ses-01/rest"; keyB="sub-104/ses-01/rest";
O.ToggleShortlist(keyA);
assert(isequal(O.GetShortlist(),keyA) && O.GetSelectedScan()==keyA);
O.ToggleShortlist(keyB);
assert(isequal(O.GetShortlist(),[keyA;keyB]) && O.GetSelectedScan()==keyB);

rings=findall(O.Figure,'Tag','CICADA_ShortlistRing');
assert(numel(rings)==6 && all(arrayfun(@(h)numel(h.XData)==2,rings)), ...
    'Both selected scans should appear on all six plots.');
assert(O.NextShortlisted()==keyA && O.GetSelectedScan()==keyA, ...
    'Next must advance in shortlist selection order.');
assert(O.NextShortlisted()==keyB && O.GetSelectedScan()==keyB, ...
    'Next must wrap around in shortlist selection order.');
assert(O.RemoveFocused()==keyA && ...
       isequal(O.GetShortlist(),keyA) && O.GetSelectedScan()==keyA, ...
    'Remove focused must drop only that scan without recording a review.');
O.ToggleShortlist(keyB); % add the second again for deselection test

O.ToggleShortlist(keyB); % deselect focused, focus remaining
assert(isequal(O.GetShortlist(),keyA) && O.GetSelectedScan()==keyA);
assert(all(arrayfun(@(h)numel(h.XData)==1,rings)));
O.ToggleShortlist(keyA);
assert(isempty(O.GetShortlist()) && O.GetSelectedScan()=="");
assert(all(arrayfun(@(h)all(isnan(h.XData)) || isempty(h.XData),rings)));

% Legacy v0.2 programmatic focus API remains supported, not an audit event.
O.SelectScan(keyA);
assert(O.GetSelectedScan()==keyA && isempty(O.GetShortlist()));
O.ClearShortlist();
assert(O.GetSelectedScan()=="");
assert(isequaln(load(fullfile(G,'group_qc.mat'),'Group_QC'), ...
    struct('Group_QC',Group_QC)));
assert(~isfolder(fullfile(root,'sub-102')), ...
    'Dashboard should not create any CICADA subject-level files.');

fprintf('PASS: multi-select toggle/next/clear, linked rings, no Group or subject writes.\n');
end

function local_close(h)
if isgraphics(h),close(h);end
end
function local_cleanup(p)
if isfolder(p),rmdir(p,'s');end
end
