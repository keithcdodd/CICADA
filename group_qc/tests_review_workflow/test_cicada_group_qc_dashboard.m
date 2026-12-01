function test_cicada_group_qc_dashboard()
% TEST_CICADA_GROUP_QC_DASHBOARD  Synthetic scalar-only dashboard smoke test.
% Tests no image processing or subject directory mutations. Requires graphics.
base = tempname;
mkdir(base);
cleaner = onCleanup(@()local_cleanup(base)); %#ok<NASGU>
groupDir = fullfile(base,'group');mkdir(groupDir);
cicadaRoot = fullfile(base,'cicada');mkdir(cicadaRoot);
subject = ["101";"102";"103";"104"];
session = repmat("01",4,1);
task = repmat("rest",4,1);
manual = logical([0;1;0;0]);
flag = logical([0;0;1;0]);
T = table(subject,session,task,manual,flag, ...
    [0.11;0.42;0.75;0.19], ...
    [2;34;96;12], ...
    [0.03;0.06;0.17;0.04], ...
    [0.04;0.08;0.19;0.05], ...
    [0.30;0.32;0.28;0.31], ...
    [0.80;0.82;0.71;0.83], ...
    [0.01;0.05;0.02;0.04], ...
    [0.6;0.5;0.4;0.7], ...
    [0.2;0.3;0.1;0.3], ...
    'VariableNames',{'subject','session','task','manually_adjusted', ...
    'cicada_outliers','mean_FD','Percent_FD_gt_point2mm', ...
    'FD_GM_mean_abs_corr','DVARS_GM_mean_abs_corr', ...
    'GM','Smoothing_Retention','Spikiness', ...
    'best_power_overlap_norm','fraction_signal_variance_kept'});
T.boldfreq_highfreq_ratio=[8;3;2;10];
T.gm_signal_jaccard=[0.18;0.12;0.07;0.19];
T.denoising_success_score=[1.1;1.3;0.9;1.0];
Group_QC = struct('final_qc_table',T, ...
    'low_boldfreq_highfreq_ratio',logical([0;0;1;0]));
save(fullfile(groupDir,'group_qc.mat'),'Group_QC');

baseCfg=struct('GroupDir',groupDir,'CicadaRoot',cicadaRoot, ...
    'Visible','off');
O=cicada_group_qc_dashboard(baseCfg);
assert(isgraphics(O.Figure,'figure') && numel(O.Metrics)==6 && ...
    O.ManualCount==1 && O.FlaggedCount==1 && ...
    numel(O.ScanKeys)==4 && ~O.ImageDataLoaded, ...
    'Core dashboard metadata incorrect.');
assert(O.ScanKeys(2)=="sub-102/ses-01/rest");
% A click should select a scan without touching any source data.
s = findobj(O.Figure,'Type','Scatter');
s = s(arrayfun(@(x)numel(x.XData)==4,s));
assert(~isempty(s),'Expected a metric scatter series.');
cb=s(1).ButtonDownFcn;
assert(~isempty(cb),'Scatter should support click-to-inspect.');
xx=s(1).XData;yy=s(1).YData;
cb(s(1),struct('IntersectionPoint',[xx(2) yy(2) 0]));
info=findobj(O.Figure,'Style','text');
assert(O.GetSelectedScan()=="sub-102/ses-01/rest", ...
    'Click did not expose the correct scan identity.');
close(O.Figure);

baseCfg.MetricSet='extended';
P=cicada_group_qc_dashboard(baseCfg);
assert(numel(P.Metrics)==9 && ~P.ImageDataLoaded);
close(P.Figure);

baseCfg.MetricSet='review';
V=cicada_group_qc_dashboard(baseCfg);
% Review plots should use available monitor height rather than 450 px.
ss=get(groot,'ScreenSize');
if ss(3)>1000 && ss(4)>750
    assert(V.Figure.Position(4)>=min(850,ss(4)-110)-20, ...
        'Review dashboard is unexpectedly short on this display.');
end
assert(numel(V.Metrics)==8 && ...
    any(V.Metrics=="Smoothing_Retention") && ...
    any(V.Metrics=="boldfreq_highfreq_ratio"), ...
    'Review preset must span complementary IC screening dimensions.');
% The static/report heading must be inside the figure, and the two
% dimensional review figure must identify CICADA-flagged scans in all panels.
header=findall(V.Figure,'Tag','CICADA_QC_FigureTitle');
key=findall(V.Figure,'Tag','CICADA_QC_FlagKey');
ftext=findall(V.Figure,'Tag','CICADA_FlaggedPointLabel');
assert(numel(header)==1 && numel(key)==1 && ...
    contains(string(key.String),'sub-103/ses-01/rest') && ...
    numel(ftext)==8 && all(strcmp({ftext.String},'F1')), ...
    'The eight-panel review must have a visible scan-key mapping.');
V.SelectScan('sub-103/ses-01/rest');
assert(V.OutlierReasons(3)=="low_boldfreq_highfreq_ratio", ...
    'Dashboard omitted the spectral-only automatic flag reason.');
close(V.Figure);

baseCfg.Metrics={'mean_FD','GM'};
Q=cicada_group_qc_dashboard(baseCfg);
assert(numel(Q.Metrics)==2 && isequal(Q.Metrics,["mean_FD";"GM"]));
close(Q.Figure);

assert(isequaln(load(fullfile(groupDir,'group_qc.mat'),'Group_QC'), ...
    struct('Group_QC',Group_QC)), ...
    'Dashboard unexpectedly altered stored Group QC.');
fprintf('PASS: QC dashboard core/extended/custom, scan selection, read-only storage.\n');
end

function local_cleanup(path)
if isfolder(path),rmdir(path,'s');end
end
