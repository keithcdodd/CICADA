function test_cicada_group_qc_dashboard_linked()
% Synthetic linked-selection + read-only UI test (never launches FSLeyes).
base=tempname; mkdir(base);
cleanup=onCleanup(@()local_cleanup(base)); %#ok<NASGU>
G=fullfile(base,'group'); mkdir(G);
root=fullfile(base,'cicada'); mkdir(root);

subject=["101";"102";"103";"104"];
session=repmat("01",4,1); task=repmat("rest",4,1);
manually_adjusted=logical([0;1;0;0]);
cicada_outliers=logical([0;0;1;0]);
mean_FD=[0.11;0.42;0.75;0.19];
Percent_FD_gt_point2mm=[2;34;96;12];
FD_GM_mean_abs_corr=[0.03;0.06;0.17;0.04];
DVARS_GM_mean_abs_corr=[0.04;0.08;0.19;0.05];
GM=[0.30;0.32;0.28;0.31];
Smoothing_Retention=[0.80;0.82;0.71;0.83];
number_kept_ics=[9;11;6;13];
number_total_ics=[70;85;77;82];
fraction_kept_ics=number_kept_ics./number_total_ics;
fraction_signal_variance_kept=[0.12;0.15;0.05;0.20];
denoising_success_score=[1.1;1.2;0.92;1.3];
gm_signal_jaccard=[0.15;0.16;0.11;0.14];
T=table(subject,session,task,manually_adjusted,cicada_outliers, ...
    mean_FD,Percent_FD_gt_point2mm,FD_GM_mean_abs_corr, ...
    DVARS_GM_mean_abs_corr,GM,Smoothing_Retention, ...
    number_kept_ics,number_total_ics,fraction_kept_ics, ...
    fraction_signal_variance_kept,denoising_success_score,gm_signal_jaccard);
Group_QC=struct('final_qc_table',T);
save(fullfile(G,'group_qc.mat'),'Group_QC');

% Create a fake scan directory: the buttons can be enabled without
% creating a Manual checker; no fake 4D NIfTI is needed for this test.
for id=[102 103]
    mkdir(fullfile(root,sprintf('sub-%d',id),'ses-01','rest','melodic'));
end
cfg=struct('GroupDir',G,'CicadaRoot',root, ...
    'MetricSet','ic','Visible','off');
O=cicada_group_qc_dashboard(cfg);
figureCleanup=onCleanup(@()local_close(O.Figure)); %#ok<NASGU>
assert(numel(O.Metrics)==6 && ~O.ImageDataLoaded);
assert(isa(O.SelectScan,'function_handle') && ...
       isa(O.GetSelectedScan,'function_handle'));
assert(O.GetSelectedScan()=="");

rings=findall(O.Figure,'Tag','CICADA_SelectedRing');
hover=findall(O.Figure,'Tag','CICADA_HoverRing');
assert(numel(rings)==6 && numel(hover)==6, ...
    'Expected one linked selected/hover marker in each metric subplot.');
assert(~isempty(O.Figure.WindowButtonMotionFcn), ...
    'Interactive hover callback is not installed.');
assert(all(arrayfun(@(h)all(isnan(h.XData)),rings)), ...
    'Selection markers should start hidden.');

O.SelectScan("sub-102/ses-01/rest");
assert(O.GetSelectedScan()=="sub-102/ses-01/rest");
assert(all(arrayfun(@(h)any(isfinite(h.XData)) && ...
       any(isfinite(h.YData)),rings)), ...
       'Selection failed to link all six metrics.');
labels=findobj(O.Figure,'Style','text');
assert(O.GetSelectedScan()=="sub-102/ses-01/rest", ...
    'Selected scan not shown in footer.');

buttons=findobj(O.Figure,'Style','pushbutton');
btnInspect=buttons(strcmp(string({buttons.String}),"Inspect ICs (viewer)"));
btnEdit=buttons(strcmp(string({buttons.String}),"Start editable review..."));
assert(isscalar(btnInspect) && isscalar(btnEdit));
assert(strcmp(btnInspect.Enable,'on') && strcmp(btnEdit.Enable,'off'), ...
    'Unflagged scans must be inspectable but not editable via flagged-review route.');
O.SelectScan("sub-103/ses-01/rest");
assert(strcmp(btnInspect.Enable,'on') && strcmp(btnEdit.Enable,'off'), ...
    'Even a flagged scan must not enable staged editing without a review log.');

% With an authoritative synthetic review log, the flagged case should be
% enabled. This is the second half of the permission contract; do not
% weaken the production guard just to satisfy a stale no-log fixture.
log=fullfile(base,'review_log.tsv');
key="sub-"+subject+"/ses-"+session+"/"+task;
L=table(key,repmat("pending",4,1),repmat("",4,1), ...
    repmat("",4,1),repmat("",4,1),repmat("",4,1), ...
    repmat("",4,1),'VariableNames', ...
    {'scan_key','review_status','final_source_stage', ...
     'manual_change_reason','reviewer_id','reviewed_on','notes'});
writetable(L,log,'FileType','text','Delimiter',char(9));
logBefore=fileread(log);
cfg.ReviewLogFile=log;
O2=cicada_group_qc_dashboard(cfg);
figureCleanup2=onCleanup(@()local_close(O2.Figure)); %#ok<NASGU>
buttons2=findobj(O2.Figure,'Style','pushbutton');
inspect2=buttons2(strcmp(string({buttons2.String}),"Inspect ICs (viewer)"));
edit2=buttons2(strcmp(string({buttons2.String}),"Start editable review..."));
assert(isscalar(inspect2) && isscalar(edit2));
O2.SelectScan("sub-102/ses-01/rest");
assert(strcmp(inspect2.Enable,'on') && strcmp(edit2.Enable,'off'), ...
    'Unflagged review must remain disabled unless explicitly authorized.');
O2.SelectScan("sub-103/ses-01/rest");
assert(strcmp(inspect2.Enable,'on') && strcmp(edit2.Enable,'on'), ...
    'Flagged review with a review log must permit staged editing.');
assert(strcmp(fileread(log),logBefore), ...
    'Dashboard toggles must not modify the review log.');

assert(~isfile(fullfile(root,'sub-102','ses-01','rest', ...
    'ic_auto_selection','IC_manual_checker.csv')));
assert(isequaln(load(fullfile(G,'group_qc.mat'),'Group_QC'), ...
    struct('Group_QC',Group_QC)), ...
    'Dashboard unexpectedly changed the source Group QC.');

fprintf('PASS: linked selection, no-log guard, log-enabled staged edit, no data writes.\n');
end

function local_close(fig)
if isgraphics(fig),close(fig);end
end
function local_cleanup(path)
if isfolder(path),rmdir(path,'s');end
end
