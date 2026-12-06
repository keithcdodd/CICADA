function O = cicada_group_qc_dashboard(cfg)
% CICADA_GROUP_QC_DASHBOARD  Interactive, descriptive Group CICADA QC overview.
%
%   O = cicada_group_qc_dashboard(struct('GroupDir',groupQCOutput));
%   O = cicada_group_qc_dashboard(struct('GroupDir',groupQCOutput, ...
%       'CicadaRoot',currentSubjectCicadaRoot,'MetricSet','extended'));
%
% Optional cfg fields:
%   MetricSet  'core' (six), 'extended' (nine), 'ic' (six),
%              'denoising' (five), or 'review' (eight complementary
%              descriptive metrics; not exclusion thresholds).
%   Metrics    custom list of numeric QC table columns (overrides MetricSet)
%   OpenInspectionReport / OpenInspectionReferenceCSV: opt-in extra windows
%   OpenStagedCSV: opt-in automatic opening of the editable stage CSV
%   Visible    'on' (default) or 'off' for unattended tests
%   AutoAdvanceReview false (default); session opt-in to open the next stage
%                     only after explicit approval. No automatic sign-off.
%   CicadaRoot existing subject-level CICADA root, enables an explicit
%              'Open selected ICs' button (never launches automatically)
%
% Uses ONLY saved Group_QC.final_qc_table. Does not read images, change
% outlier criteria, update review logs, relabel ICs or process scans.
% Hover links acquisition markers across panels; clicking toggles a TEMPORARY
% multi-scan inspection shortlist (not a manual review or QC flag).
% Shortlist membership is never written to a Group QC or review file.
% Inspect ICs reuses CICADA's label-aware viewer WITHOUT a Manual checker.
% An editable Group review now opens a staging folder OUTSIDE derivatives.
% Launching a viewer or staging a checker does not create a canonical Manual
% checker, approve a decision, or run denoising.
% The review button toggles between START and FINISH. The FINISH path
% automatically detects a staged FSLeyes export, previews exact changes,
% asks for optional notes and explicit approval, and advances. Internal
% hash/audit/conflict guards remain active; window close never commits.

assert(nargin == 1 && isstruct(cfg) && isscalar(cfg) && ...
    isfield(cfg,'GroupDir') && ~isempty(cfg.GroupDir), ...
    'Specify cfg.GroupDir for saved Group QC.');
G = char(string(cfg.GroupDir));
matFile = fullfile(G,'group_qc.mat');
assert(isfile(matFile),'Group QC result missing: %s',matFile);
S = struct();
[S.Group_QC,~,dashboardGroupHash] = cicada_group_load_review_context(matFile,false);
assert(isfield(S,'Group_QC') && isfield(S.Group_QC,'final_qc_table') && ...
    istable(S.Group_QC.final_qc_table), ...
    'Group QC result has no final_qc_table.');
T = S.Group_QC.final_qc_table;
n = height(T);
assert(n>0,'Group QC table contains no acquisitions.');
required = {'subject','session','task','cicada_outliers'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Group QC is missing scan identifiers or CICADA outlier flags.');

sub = regexprep(strip(string(T.subject)),'^sub-','');
ses = regexprep(strip(string(T.session)),'^ses-','');
task = strip(string(T.task));
assert(all(~ismissing(sub) & ~ismissing(ses) & ~ismissing(task) & ...
    strlength(sub)>0 & strlength(ses)>0 & strlength(task)>0), ...
    'Scan identifiers must be nonempty.');
scanKeys = "sub-"+sub+"/ses-"+ses+"/"+task;
assert(numel(unique(scanKeys))==n, ...
    'Duplicate scan keys; dashboard cannot select an acquisition safely.');
flagged = local_binary(T.cicada_outliers,'cicada_outliers');
reasonFields={'high_retained_motion','low_gm_jaccard', ...
    'low_GM_NotGM_mean_var_prop','low_power_overlap', ...
    'low_boldfreq_highfreq_ratio','low_ics_labeled_signal', ...
    'improvement_screen_failed'};
outlierReasons=repmat("",n,1);
for j=1:numel(reasonFields)
    f=reasonFields{j};
    if ismember(f,T.Properties.VariableNames)
        mask=local_binary(T.(f),f);
    elseif isfield(S.Group_QC,f)
        mask=local_binary(S.Group_QC.(f),f);
    else
        continue
    end
    assert(numel(mask)==n,'Outlier reason length mismatch for %s.',f);
    for i=find(mask(:)).'
        if strlength(outlierReasons(i))>0
            outlierReasons(i)=outlierReasons(i)+" | ";
        end
        outlierReasons(i)=outlierReasons(i)+string(f);
    end
end
outlierReasons(flagged & strlength(outlierReasons)==0)="reason_unavailable_in_saved_qc";
outlierReasons(strlength(outlierReasons)==0)="none";
manual = false(n,1);
if ismember('manually_adjusted',T.Properties.VariableNames)
    manual = local_binary(T.manually_adjusted,'manually_adjusted');
end

metricSet='core';
if isfield(cfg,'MetricSet') && ~isempty(cfg.MetricSet)
    metricSet=lower(char(string(cfg.MetricSet)));
end
assert(ismember(metricSet,{'core','extended','ic','denoising','review'}), ...
    'MetricSet must be core, extended, ic, denoising, or review.');
core = {'mean_FD','Percent_FD_gt_point2mm', ...
    'FD_GM_mean_abs_corr','DVARS_GM_mean_abs_corr', ...
    'GM','Smoothing_Retention'};
extra = {'Spikiness','best_power_overlap_norm', ...
    'fraction_signal_variance_kept'};
icMetrics = {'number_kept_ics','number_total_ics', ...
    'fraction_kept_ics','fraction_signal_variance_kept', ...
    'denoising_success_score','gm_signal_jaccard'};
% Five candidate post-CICADA QC panels. No new outlier criterion.
% Retain the historical 'core' default until broader validation.
denoisingMetrics={'FD_GM_mean_abs_corr','DVARS_GM_mean_abs_corr', ...
    'denoising_success_score','gm_signal_jaccard', ...
    'fraction_signal_variance_kept'};
% Optional multifaceted IC-review view: motion, transients, IC spectra,
% IC temporal features, spatial coherence, spatial support, composition,
% and relative GM/non-GM QC correlation change. Not a new classifier.
reviewMetrics={'FD_GM_mean_abs_corr','DVARS_GM_mean_abs_corr', ...
    'boldfreq_highfreq_ratio','Spikiness', ...
    'Smoothing_Retention','gm_signal_jaccard', ...
    'fraction_signal_variance_kept','denoising_success_score'};
if isfield(cfg,'Metrics') && ~isempty(cfg.Metrics)
    metrics = cellstr(string(cfg.Metrics(:)));
else
    metrics = core;
    if strcmp(metricSet,'extended'), metrics=[core,extra]; end
    if strcmp(metricSet,'ic'), metrics=icMetrics; end
    if strcmp(metricSet,'denoising'),metrics=denoisingMetrics;end
    if strcmp(metricSet,'review'),metrics=reviewMetrics;end
end
assert(numel(unique(metrics))==numel(metrics), ...
    'Requested dashboard metrics must be unique.');
missing = metrics(~ismember(metrics,T.Properties.VariableNames));
if ~isempty(missing)
    warning('CICADA:QCDashboard:MetricMissing', ...
        'Omitting unavailable metrics: %s',strjoin(missing,', '));
end
metrics = metrics(ismember(metrics,T.Properties.VariableNames));
assert(~isempty(metrics),'No requested metric is present in saved Group QC.');
for k=1:numel(metrics)
    x=T.(metrics{k});
    assert((isnumeric(x) || islogical(x)) && isvector(x) && numel(x)==n, ...
        'Metric %s must contain one numeric value per scan.',metrics{k});
end

labels = containers.Map( ...
    [core,extra,icMetrics(1:3),icMetrics(5:6)], ...
    {'Mean FD (mm)','Frames with FD > 0.2 mm (%)', ...
    'GM-FD absolute correlation','GM-DVARS absolute correlation', ...
    'GM metric','Smoothing retention','Spikiness', ...
    'Best power overlap (normalized)','Fraction signal variance retained', ...
    'Signal ICs','Total ICs','Fraction signal ICs', ...
        'GM/non-GM QC enrichment (DS)','GM signal Jaccard'});
labels('boldfreq_highfreq_ratio')='BOLD/Highfreq (IC feature ratio)';

visible = 'on';
if isfield(cfg,'Visible') && ~isempty(cfg.Visible)
    visible = lower(char(string(cfg.Visible)));
end
assert(ismember(visible,{'on','off'}),'Visible must be on or off.');
% For large cohort QC, do not open a browser report for every inspection.
% Researchers may opt in when useful for a particular review session.
openInspectionReport=false;
if isfield(cfg,'OpenInspectionReport') && ~isempty(cfg.OpenInspectionReport)
    assert(islogical(cfg.OpenInspectionReport) && isscalar(cfg.OpenInspectionReport), ...
        'OpenInspectionReport must be a scalar logical.');
    openInspectionReport=cfg.OpenInspectionReport;
end
% Extra reference spreadsheet windows are opt-in; the file remains
% available from the viewer result even when it is not opened.
openInspectionReferenceCSV=false;
if isfield(cfg,'OpenInspectionReferenceCSV') && ...
        ~isempty(cfg.OpenInspectionReferenceCSV)
    assert(islogical(cfg.OpenInspectionReferenceCSV) && ...
        isscalar(cfg.OpenInspectionReferenceCSV), ...
        'OpenInspectionReferenceCSV must be a scalar logical.');
    openInspectionReferenceCSV=cfg.OpenInspectionReferenceCSV;
end
allowDiscretionaryReview=false;
if isfield(cfg,'AllowDiscretionaryReview') && ...
        ~isempty(cfg.AllowDiscretionaryReview)
    assert(islogical(cfg.AllowDiscretionaryReview) && ...
        isscalar(cfg.AllowDiscretionaryReview), ...
        'AllowDiscretionaryReview must be a scalar logical.');
    allowDiscretionaryReview=cfg.AllowDiscretionaryReview;
end
reviewLog='';
if isfield(cfg,'ReviewLogFile') && ~isempty(cfg.ReviewLogFile)
    reviewLog=char(string(cfg.ReviewLogFile));
    assert(isfile(reviewLog),'ReviewLogFile does not exist: %s',reviewLog);
end
workspace=fullfile(getenv('HOME'),'Downloads','CICADA_review_staging');
if isfield(cfg,'ReviewWorkspaceRoot') && ~isempty(cfg.ReviewWorkspaceRoot)
    workspace=char(string(cfg.ReviewWorkspaceRoot));
end
root = '';
if isfield(cfg,'CicadaRoot') && ~isempty(cfg.CicadaRoot)
    root = char(string(cfg.CicadaRoot));
    assert(isfolder(root),'CicadaRoot is not accessible: %s',root);
end

numMetrics = numel(metrics);
cols = min(3,numMetrics);
figWidth = 1200;
if strcmp(metricSet,'review') && numMetrics==8
    cols=4; figWidth=1520; % Four columns x two rows, optional local view
end
rows = ceil(numMetrics/cols);
% Give two-row review plots enough vertical room without creating a window
% larger than the current primary display. Figure export can use a larger
% offscreen size independently of the interactive GUI dimensions.
figHeight = 450 + max(0,rows-2)*245;
if strcmp(metricSet,'review') && numMetrics==8
    figHeight=max(figHeight,850);
end
screen=get(groot,'ScreenSize');
if numel(screen)==4 && all(isfinite(screen)) && screen(3)>640 && screen(4)>480
    figWidth=min(figWidth,max(640,screen(3)-80));
    figHeight=min(figHeight,max(480,screen(4)-110));
    figLeft=screen(1)+max(10,floor((screen(3)-figWidth)/2));
    figBottom=screen(2)+max(40,floor((screen(4)-figHeight)/2));
else
    figLeft=100; figBottom=100; % noninteractive/offscreen environments
end
fig = figure('Name','CICADA Group QC distributions', ...
    'NumberTitle','off','Color','w','Visible','off', ...
    'Position',[figLeft figBottom figWidth figHeight], ...
    'Tag','CICADA_Group_QC_Dashboard');
layout = tiledlayout(fig,rows,cols,'Padding','compact', ...
    'TileSpacing','compact');
% Reserve a real, unclipped heading strip above the two-row review figure.
% The existing legend remains above the first axes, below the heading.
if strcmp(metricSet,'review') && numMetrics==8
    layout.Position = [0.045 0.205 0.92 0.67];
else
    layout.Position = [0.045 0.205 0.92 0.735];
end
selectedIndex = NaN; % focused scan for optional viewer/editor controls
shortlistOrder = zeros(0,1); % selection order, temporary in this figure only
activeStage = []; % only one uncommitted stage is managed by this dashboard
completedHere = false(n,1); % local signoffs; Group QC flags stay frozen
lastReviewer = ""; % session-only default; never written until approval
if isfield(cfg,'ReviewerID') && ~isempty(cfg.ReviewerID)
    lastReviewer=string(cfg.ReviewerID);
    assert(isscalar(lastReviewer) && ~ismissing(lastReviewer), ...
        'ReviewerID must be a nonmissing scalar.');
end
lastReviewStatus = ""; % transient dashboard confirmation
autoAdvance=false;
if isfield(cfg,'AutoAdvanceReview')
    assert(islogical(cfg.AutoAdvanceReview) && isscalar(cfg.AutoAdvanceReview), ...
        'AutoAdvanceReview must be a scalar logical.');
    autoAdvance=cfg.AutoAdvanceReview;
end
hoveredIndex = NaN;
hoverMetric = NaN;
axesByMetric = gobjects(numMetrics,1);
selectedRings = gobjects(numMetrics,1);
shortlistRings = gobjects(numMetrics,1);
hoverRings = gobjects(numMetrics,1);
metricValues = cell(numMetrics,1);
visibleMembers = cell(numMetrics,1);

infoLabel = uicontrol(fig,'Style','text','Units','normalized', ...
    'Position',[0.035 0.019 0.93 0.075], ...
    'HorizontalAlignment','left','BackgroundColor','white', ...
    'FontSize',10,'String', ...
    'Hover to link scans; click to add/remove from the temporary inspection shortlist.');
nextButton = uicontrol(fig,'Style','pushbutton', ...
    'Units','normalized','Position',[0.04 0.107 0.16 0.058], ...
    'String','Next shortlisted', ...
    'TooltipString','Focus the next acquisition from the temporary shortlist.', ...
    'Enable','off','Callback',@next_shortlisted);
removeButton = uicontrol(fig,'Style','pushbutton', ...
    'Units','normalized','Position',[0.21 0.107 0.17 0.058], ...
    'String','Remove focused / next', ...
    'TooltipString','Remove focused scan from the temporary shortlist and focus the next; NOT a review decision.', ...
    'Enable','off','Callback',@remove_focused_callback);
clearButton = uicontrol(fig,'Style','pushbutton', ...
    'Units','normalized','Position',[0.39 0.107 0.14 0.058], ...
    'String','Clear shortlist', ...
    'TooltipString','Clear temporary shortlist. No files or review history are changed.', ...
    'Enable','off','Callback',@clear_shortlist_callback);
inspectButton = uicontrol(fig,'Style','pushbutton', ...
    'Units','normalized','Position',[0.57 0.107 0.19 0.058], ...
    'String','Inspect ICs (viewer)', ...
    'TooltipString','View labeled IC maps; report and reference CSV are opt-in. No review decision.', ...
    'Enable','off','Callback',@inspect_selected_ics);
editButton = uicontrol(fig,'Style','pushbutton', ...
    'Units','normalized','Position',[0.77 0.107 0.19 0.058], ...
    'String','Start editable review...', ...
    'TooltipString','Start a staged review, or preview/approve an active stage. No implicit save.', ...
    'Enable','off','Interruptible','off','BusyAction','cancel', ...
    'Callback',@open_editable_review);

pendingButton=uicontrol(fig,'Style','pushbutton','Units','normalized', ...
    'Position',[0.04 0.168 0.22 0.033],'String','Start pending flagged review', ...
    'Tag','CICADA_StartPendingReview','Enable','off', ...
    'Interruptible','off','BusyAction','cancel','Callback',@start_pending_review);
autoAdvanceBox=uicontrol(fig,'Style','checkbox','Units','normalized', ...
    'Position',[0.28 0.168 0.32 0.033],'String','Auto-open next review after approval', ...
    'Tag','CICADA_AutoAdvanceReview','BackgroundColor','white', ...
    'Value',double(autoAdvance),'Enable','off', ...
    'Callback',@toggle_auto_advance);
if ~isempty(root) && ~isempty(reviewLog)
    set(pendingButton,'Enable','on');set(autoAdvanceBox,'Enable','on');
end

% Horizontal jitter is display-only. X never represents an acquisition metric.
jitter = 1 + 0.145*sin((1:n)'*2.4);
colors = repmat([0.43 0.43 0.43],n,1);
colors(manual,:) = repmat([0.92 0.42 0.09],nnz(manual),1);
% Existing CICADA flags override Manual color, if both are true.
colors(flagged,:) = repmat([0.83 0.18 0.18],nnz(flagged),1);
pointSize = 24*ones(n,1);
pointSize(manual)=70;
pointSize(flagged)=92;

for k=1:numMetrics
    ax = nexttile(layout,k);
    hold(ax,'on');
    rawVals = T.(metrics{k});
    vals = double(rawVals(:));
    valid = isfinite(vals);
    if nnz(valid)>=3
        boxchart(ax,ones(nnz(valid),1),vals(valid), ...
            'BoxFaceAlpha',0.13,'MarkerStyle','none', ...
            'HandleVisibility','off');
    end
    members = find(valid);
    axesByMetric(k) = ax;
    metricValues{k} = vals;
    visibleMembers{k} = members;
    h = scatter(ax,jitter(valid),vals(valid), ...
        pointSize(valid),colors(valid,:),'filled', ...
        'MarkerFaceAlpha',0.92,'HitTest','on', ...
        'PickableParts','visible');
    % Bind immutable acquisition-row identities to this specific scatter.
    % GUI callbacks must not depend on mutable nested-workspace variables.
    h.UserData = members;
    h.ButtonDownFcn = @select_point;
    if ~isempty(members)
        h.DataTipTemplate.DataTipRows = [ ...
            dataTipTextRow('Scan',scanKeys(valid)), ...
            dataTipTextRow('Value',vals(valid)), ...
            dataTipTextRow('Manual CICADA',string(manual(valid))), ...
            dataTipTextRow('CICADA flagged',string(flagged(valid))), ...
            dataTipTextRow('Automatic flag reasons',outlierReasons(valid))];
    end
    % Linked acquisition markers: overlays are never selectable themselves.
    hoverRings(k) = scatter(ax,nan,nan,155,'o', ...
        'MarkerEdgeColor',[0.08 0.58 0.22],'LineWidth',2.4, ...
        'HitTest','off','PickableParts','none', ...
        'HandleVisibility','off','Tag','CICADA_HoverRing');
    shortlistRings(k) = scatter(ax,nan,nan,125,'o', ...
        'MarkerEdgeColor',[0.56 0.21 0.70],'LineWidth',2.1, ...
        'HitTest','off','PickableParts','none', ...
        'HandleVisibility','off','Tag','CICADA_ShortlistRing');
    selectedRings(k) = scatter(ax,nan,nan,215,'o', ...
        'MarkerEdgeColor',[0.05 0.33 0.90],'LineWidth',2.5, ...
        'HitTest','off','PickableParts','none', ...
        'HandleVisibility','off','Tag','CICADA_SelectedRing');
    % Label only true CICADA exclusions, never descriptive whisker extremes.
    % Short IDs are repeated across the eight panels to link each red dot;
    % a compact full scan-key legend appears in the top heading strip.
    if strcmp(metricSet,'review') && numMetrics==8 && ...
            nnz(flagged)>0 && nnz(flagged)<=4
        frows=find(flagged);
        for j=1:numel(frows)
            i=frows(j);
            if valid(i)
                text(ax,jitter(i)+0.012,vals(i),sprintf('F%d',j), ...
                    'FontSize',8,'Color',[0.65 0.1 0.1], ...
                    'HorizontalAlignment','left', ...
                    'VerticalAlignment','middle','Interpreter','none', ...
                    'Clipping','on','HitTest','off', ...
                    'PickableParts','none','Tag','CICADA_FlaggedPointLabel');
            end
        end
    end
    if isKey(labels,metrics{k})
        title(ax,labels(metrics{k}),'Interpreter','none');
    else
        title(ax,strrep(metrics{k},'_',' '),'Interpreter','none');
    end
    xlim(ax,[0.76,1.24]);
    xticks(ax,[]);
    grid(ax,'on');
    hold(ax,'off');
end

% Legend markers are illustrative only, not duplicate QC observations.
legendAx = nexttile(layout,1);
hold(legendAx,'on');
lg1=scatter(legendAx,nan,nan,25,[0.43 0.43 0.43],'filled');
lg2=scatter(legendAx,nan,nan,70,[0.92 0.42 0.09],'filled');
lg3=scatter(legendAx,nan,nan,92,[0.83 0.18 0.18],'filled');
legend(legendAx,[lg1,lg2,lg3], ...
    {'Other acquisition','Manual-adjusted','CICADA flagged'}, ...
    'Location','northoutside','Orientation','horizontal', ...
    'AutoUpdate','off');
hold(legendAx,'off');
if strcmp(metricSet,'review') && numMetrics==8
    % A figure-normalized heading (rather than sgtitle + northoutside
    % legend) leaves room for the title in both the GUI and saved PNG.
    annotation(fig,'textbox',[0.07 0.958 0.86 0.028], ...
        'String',sprintf('CICADA Group QC | %d scans | %d Manual | %d flagged', ...
            n,nnz(manual),nnz(flagged)), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontSize',12,'FontWeight','bold','EdgeColor','none', ...
        'Interpreter','none','Tag','CICADA_QC_FigureTitle');
    if nnz(flagged)==0
        caption='No current CICADA outliers; other QC extremes remain descriptive.';
    elseif nnz(flagged)<=4
        frows=find(flagged);
        keys=cell(numel(frows),1);
        for j=1:numel(frows)
            keys{j}=sprintf('F%d: %s',j,char(scanKeys(frows(j))));
        end
        caption=['CICADA outlier IDs: ',strjoin(keys,'  |  ')];
    else
        caption=sprintf(['%d current CICADA outliers; scan names are in ', ...
            'CICADA_group_review_attention.csv'],nnz(flagged));
    end
    annotation(fig,'textbox',[0.05 0.927 0.90 0.025], ...
        'String',caption,'HorizontalAlignment','center', ...
        'VerticalAlignment','middle','FontSize',9,'EdgeColor','none', ...
        'Interpreter','none','Tag','CICADA_QC_FlagKey');
else
    sgtitle(layout,sprintf('CICADA Group QC | %d scans | %d Manual | %d flagged', ...
        n,nnz(manual),nnz(flagged)));
end
set(fig,'WindowButtonMotionFcn',@hover_point);
if strcmp(visible,'on'),set(fig,'Visible','on'); end

O = struct('Figure',fig,'GroupDir',string(G), ...
    'ScanKeys',scanKeys,'Metrics',string(metrics(:)), ...
    'ManualCount',nnz(manual),'FlaggedCount',nnz(flagged), ...
    'OutlierReasons',outlierReasons, ...
    'ImageDataLoaded',false, ...
    'GetSelectedScan',@get_selected_scan, ...
    'SelectScan',@select_scan_by_key, ...
    'ToggleShortlist',@toggle_shortlist_by_key, ...
    'GetShortlist',@get_shortlist, ...
    'ClearShortlist',@clear_shortlist, ...
    'NextShortlisted',@advance_shortlist, ...
    'RemoveFocused',@remove_focused);

    function select_point(src,evt)
        % A real scatter-click must resolve to a VALID table row, not the
        % scatter-local point position (which skips missing metric values).
        plotRows = src.UserData(:);
        xx = src.XData(:); yy = src.YData(:);
        assert(numel(plotRows)==numel(xx) && numel(xx)==numel(yy) && ...
            all(isfinite(plotRows) & plotRows==fix(plotRows) & ...
                plotRows>=1 & plotRows<=n), ...
            'CICADA:QCDashboard:InvalidPointMap', ...
            'Scatter point-to-acquisition mapping is invalid.');
        if isempty(plotRows) || isempty(evt.IntersectionPoint),return;end
        pos = evt.IntersectionPoint;
        if numel(pos)<2 || any(~isfinite(pos(1:2))),return;end
        xr=max(max(xx)-min(xx),0.25);
        yr=max(max(yy)-min(yy),eps);
        dist=((xx-pos(1))./xr).^2 + ((yy-pos(2))./yr).^2;
        [distance,j]=min(dist);
        if isempty(j) || ~isfinite(distance),return;end
        toggle_shortlist_index(plotRows(j));
    end

    function select_scan_by_key(key)
        [found,idx]=ismember(string(key),scanKeys);
        assert(isscalar(found) && found,'Unknown dashboard scan key.');
        selectedIndex=idx;
        update_rings(selectedRings,selectedIndex);
        update_buttons();
        update_status();
    end

    function key=get_selected_scan()
        key="";
        if ~isnan(selectedIndex),key=scanKeys(selectedIndex);end
    end

    function keys=get_shortlist()
        keys=scanKeys(shortlistOrder);
    end

    function toggle_shortlist_by_key(key)
        [found,idx]=ismember(string(key),scanKeys);
        assert(isscalar(found) && found,'Unknown dashboard scan key.');
        toggle_shortlist_index(idx);
    end

    function toggle_shortlist_index(idx)
        % Explicitly toggling a dot changes in-memory *inspection intent* only.
        % Fail at the point of invalid input, before corrupting GUI state.
        assert(isnumeric(idx) && isscalar(idx) && isfinite(idx) && ...
            idx==fix(idx) && idx>=1 && idx<=n, ...
            'CICADA:QCDashboard:InvalidScanIndex', ...
            'The selected acquisition row must be an integer in 1..%d.',n);
        pos=find(shortlistOrder==idx,1);
        if isempty(pos)
            shortlistOrder(end+1,1)=idx;
            selectedIndex=idx;
        else
            shortlistOrder(pos)=[];
            if isequal(selectedIndex,idx)
                if isempty(shortlistOrder)
                    selectedIndex=NaN;
                else
                    selectedIndex=shortlistOrder(1);
                end
            end
        end
        update_shortlist();
    end

    function remove_focused_callback(~,~)
        remove_focused();
    end

    function key=remove_focused()
        % Not a recorded acceptance, rejection, or IC decision.
        key="";
        if isnan(selectedIndex),return;end
        j=find(shortlistOrder==selectedIndex,1);
        if isempty(j),return;end
        shortlistOrder(j)=[];
        if isempty(shortlistOrder)
            selectedIndex=NaN;
        else
            selectedIndex=shortlistOrder(min(j,numel(shortlistOrder)));
            key=scanKeys(selectedIndex);
        end
        update_shortlist();
    end

    function clear_shortlist_callback(~,~)
        clear_shortlist();
    end

    function clear_shortlist()
        shortlistOrder=zeros(0,1);
        selectedIndex=NaN;
        update_shortlist();
    end

    function next_shortlisted(~,~)
        advance_shortlist();
    end

    function key=advance_shortlist()
        % Cycle in the user's click order. No implicit completion/acceptance.
        key="";
        if isempty(shortlistOrder),return;end
        j=find(shortlistOrder==selectedIndex,1);
        if isempty(j) || j==numel(shortlistOrder)
            j=1;
        else
            j=j+1;
        end
        selectedIndex=shortlistOrder(j);
        key=scanKeys(selectedIndex);
        update_rings(selectedRings,selectedIndex);
        update_buttons();
        update_status();
    end

    function update_shortlist()
        for kk=1:numMetrics
            shortlistRows=shortlistOrder;
            shortlistRows=shortlistRows(isfinite(metricValues{kk}(shortlistRows)));
            set(shortlistRings(kk), ...
                'XData',jitter(shortlistRows),'YData',metricValues{kk}(shortlistRows));
        end
        update_rings(selectedRings,selectedIndex);
        update_buttons();
        update_status();
    end

    function hover_point(~,~)
        % Figure callback: nearest point within ~11 screen pixels of cursor.
        % No writes, tooltips, or click actions. Handles missing metric data.
        if ~isgraphics(fig),return;end
        cursor=get(fig,'CurrentPoint');
        next=NaN; nextMetric=NaN; bestDistance=11;
        for kk=1:numMetrics
            ax=axesByMetric(kk);
            hoverRows=visibleMembers{kk};
            if isempty(hoverRows) || ~isgraphics(ax),continue;end
            boxPx=getpixelposition(ax,true);
            if cursor(1)<boxPx(1) || cursor(1)>boxPx(1)+boxPx(3) || ...
                    cursor(2)<boxPx(2) || cursor(2)>boxPx(2)+boxPx(4)
                continue
            end
            localCursor=get(ax,'CurrentPoint');
            localCursor=localCursor(1,1:2);
            xl=xlim(ax); yl=ylim(ax);
            xr=diff(xl); yr=diff(yl);
            if xr<=0 || yr<=0,continue;end
            xx=jitter(hoverRows);
            yy=metricValues{kk}(hoverRows);
            distance=hypot((xx-localCursor(1))*boxPx(3)/xr, ...
                (yy-localCursor(2))*boxPx(4)/yr);
            [d,j]=min(distance);
            if d<bestDistance
                bestDistance=d;
                next=hoverRows(j);
                nextMetric=kk;
            end
        end
        if isequaln(hoveredIndex,next) && isequaln(hoverMetric,nextMetric)
            return
        end
        hoveredIndex=next;
        hoverMetric=nextMetric;
        update_rings(hoverRings,hoveredIndex);
        update_status();
    end

    function update_rings(rings,index)
        for kk=1:numMetrics
            if isnan(index) || ~isfinite(metricValues{kk}(index))
                set(rings(kk),'XData',nan,'YData',nan);
            else
                set(rings(kk),'XData',jitter(index), ...
                    'YData',metricValues{kk}(index));
            end
        end
    end

    function update_status()
        hoverLine='HOVER (green ring): move across the plots to inspect scans';
        selectedLine=sprintf('SHORTLIST: %d temporary selections (purple) | click to toggle; Next to cycle',numel(shortlistOrder));
        if ~isnan(hoveredIndex)
            value=metricValues{hoverMetric}(hoveredIndex);
            hoverLine=sprintf('HOVER: %s | %s = %.5g', ...
                char(scanKeys(hoveredIndex)),metrics{hoverMetric},value);
        end
        if ~isnan(selectedIndex)
            selectedLine=sprintf('FOCUSED: %s | Manual: %s | Flagged: %s | Shortlist: %d', ...
                char(scanKeys(selectedIndex)),local_yesno(manual(selectedIndex)), ...
                local_yesno(flagged(selectedIndex)),numel(shortlistOrder));
            if flagged(selectedIndex)
                selectedLine=sprintf('%s | Reasons: %s', ...
                    selectedLine,char(outlierReasons(selectedIndex)));
            end
        end
        if ~isempty(activeStage)
            selectedLine=sprintf('STAGED (NOT APPROVED): %s | Finish via review button', ...
                char(activeStage.ScanKey));
        elseif strlength(lastReviewStatus)>0
            selectedLine=sprintf('%s | %s',selectedLine,char(lastReviewStatus));
        end
        set(infoLabel,'String',sprintf('%s\n%s',hoverLine,selectedLine));
    end

    function taskDir=selected_task_dir()
        assert(~isnan(selectedIndex),'Select a scan first.');
        assert(~isempty(root),'A subject-level CICADA root is required.');
        taskDir=fullfile(root,char("sub-"+sub(selectedIndex)), ...
            char("ses-"+ses(selectedIndex)),char(task(selectedIndex)));
    end

    function update_buttons()
        canInspect='off'; canEdit='off';
        if ~isnan(selectedIndex) && ~isempty(root)
            taskDir=selected_task_dir();
            if isfolder(fullfile(taskDir,'melodic'))
                canInspect='on';
                % Unflagged reviews require explicit opt-in AND a rationale at start.
                if (flagged(selectedIndex) || allowDiscretionaryReview) && ...
                        ~isempty(reviewLog) && ...
                        exist('cicada_group_review_stage','file')==2
                    canEdit='on';
                end
            end
        end
        set(inspectButton,'Enable',canInspect);
        if ~isempty(activeStage)
            % Finish is tied to the staged scan, not the current plot focus.
            canEdit='on';
            set(editButton,'String','Finish staged review...');
        else
            set(editButton,'String','Start editable review...');
        end
        set(editButton,'Enable',canEdit);
        if ~isempty(root) && ~isempty(reviewLog) && isempty(activeStage)
            set(pendingButton,'Enable','on');
        else
            set(pendingButton,'Enable','off');
        end
        enabled='off'; if ~isempty(shortlistOrder),enabled='on';end
        set(nextButton,'Enable',enabled);
        set(clearButton,'Enable',enabled);
        enabledRemove='off';
        if ~isnan(selectedIndex) && any(shortlistOrder==selectedIndex)
            enabledRemove='on';
        end
        set(removeButton,'Enable',enabledRemove);
    end

    function inspect_selected_ics(~,~)
        % Reuse the familiar CICADA viewer with verified Group-selected
        % labels. This never creates or modifies subject Manual checkers.
        taskDir=selected_task_dir();
        if ~isfolder(fullfile(taskDir,'melodic'))
            errordlg('Missing scan MELODIC folder.','IC inspection');return
        end
        assert(isfield(S.Group_QC,'Provenance') && ...
            isfield(S.Group_QC.Provenance,'Runs') && ...
            numel(S.Group_QC.Provenance.Runs)==n && ...
            isfield(S.Group_QC.Provenance.Runs,'ICSelectionFile'), ...
            'No scan-level selected IC provenance for inspection.');
        source='Auto'; if manual(selectedIndex),source='Manual';end
        producerFile=char(string( ...
            S.Group_QC.Provenance.Runs(selectedIndex).ICSelectionFile));
        assert(isfile(producerFile), ...
            'The selected Group IC provenance file is missing: %s',producerFile);
        assert(exist('cicada_review_ics','file')==2, ...
            'cicada_review_ics is not on the MATLAB path.');
        cicada_review_ics(taskDir,'InspectionOnly',true, ...
            'SelectedSource',source,'GroupSelectionFile',producerFile, ...
            'OpenCSV',false, ...
            'OpenReferenceCSV',openInspectionReferenceCSV, ...
            'OpenReport',openInspectionReport,'Layout','auto');
        fprintf('Viewer inspection only: %s, selected %s labels.\n', ...
            char(scanKeys(selectedIndex)),source);
    end

    function toggle_auto_advance(src,~)
        autoAdvance=logical(get(src,'Value'));
    end

    function start_pending_review(~,~)
        if ~isempty(activeStage),return;end
        try
            pending=cicada_group_review_queue(struct('GroupDir',G, ...
                'CicadaRoot',root,'ReviewLogFile',reviewLog),false);
            [found,idx]=ismember(pending.Pending.scan_key,scanKeys);
            idx=idx(found);
            idx=idx(~completedHere(idx));
            if ~isempty(shortlistOrder)
                idx=shortlistOrder(ismember(shortlistOrder,idx));
            end
            if isempty(idx)
                lastReviewStatus="No pending flagged review in the selected scope.";
                update_status();return
            end
            select_scan_by_key(scanKeys(idx(1)));
            open_editable_review([],[]);
        catch ME
            errordlg(ME.message,'CICADA review not started');
        end
    end

    function open_editable_review(src,~)
        if ~isempty(activeStage)
            finish_staged_review();
            return
        end
        if isnan(selectedIndex) || isempty(root),return;end
        taskDir=selected_task_dir();
        key=scanKeys(selectedIndex);
        if ~isfolder(taskDir)
            errordlg(sprintf('Missing scan directory: %s',taskDir), ...
                'CICADA review');return
        end
        assert(~isempty(reviewLog), ...
            'ReviewLogFile is required for staged editable review.');
        % The user has already clicked Start editable review. Starting only
        % creates an isolated draft; an explicit later approval is required.
        stageCfg=struct('Action','start','GroupDir',G, ...
            'CicadaRoot',root,'ReviewLogFile',reviewLog, ...
            'ReviewWorkspaceRoot',workspace,'ScanKey',key, ...
            'OpenInspectionReport',openInspectionReport, ...
            'ExpectedGroupSHA256',dashboardGroupHash);
        if isfield(cfg,'OpenStagedCSV')
            stageCfg.OpenStagedCSV=cfg.OpenStagedCSV;
        end
        % Only a deliberate button click may authorize a previously accepted
        % Auto decision. Never re-review automatically during advancement.
        try
            current=cicada_group_review_queue(struct('GroupDir',G, ...
                'CicadaRoot',root,'ReviewLogFile',reviewLog),false,key);
            Q=current.Queue;
            if Q.review_complete || Q.review_unresolved
                if isempty(src),return;end
                cicada_group_check_auto_rereview(Q);
                entry=inputdlg({'Why revisit the previous Auto acceptance? (Required)'}, ...
                    sprintf('Intentional re-review: %s',char(key)),[3 75],{''});
                if isempty(entry),return;end
                stageCfg.AllowReReview=true;
                stageCfg.ReReviewReason=strtrim(entry{1});
            end
        catch ME
            errordlg(ME.message,'CICADA review not started');return
        end
        if ~flagged(selectedIndex) && isfield(stageCfg,'AllowReReview')
            stageCfg.AllowDiscretionaryReview=true;
            stageCfg.DiscretionaryReason=stageCfg.ReReviewReason;
        elseif ~flagged(selectedIndex)
            % Do not turn ordinary inspection into a discretionary review.
            % One explicit rationale is required for every unflagged scan.
            entry=inputdlg({['Why review this UNFLAGGED acquisition? ', ...
                '(Required; recorded in the audit event)']}, ...
                sprintf('Authorize discretionary review: %s',char(key)), ...
                [3 75],{''});
            if isempty(entry),return;end
            stageCfg.AllowDiscretionaryReview=true;
            stageCfg.DiscretionaryReason=strtrim(entry{1});
        end
        if isfield(cfg,'LaunchReviewViewer')
            assert(islogical(cfg.LaunchReviewViewer) && isscalar(cfg.LaunchReviewViewer), ...
                'LaunchReviewViewer must be a scalar logical.');
            stageCfg.LaunchViewer=cfg.LaunchReviewViewer;
        end
        try
            stage=cicada_group_review_stage(stageCfg);
        catch ME
            errordlg(sprintf('Could not start review:\n%s',ME.message), ...
                'CICADA review not started');
            return
        end
        activeStage=stage;
        lastReviewStatus="";
        setappdata(fig,'CICADA_LastStagedReview',stage);
        update_buttons();
        update_status();
        fprintf('StageDirectory for preview/commit: %s\n', ...
            char(stage.StageDirectory));
    end

    function finish_staged_review()
        if isempty(activeStage),return;end
        stagedKey=char(activeStage.ScanKey);
        % Native export names vary; discover only files in this fresh stage.
        % Stage helper validates the chosen file and rejects conflicts.
        previewCfg=struct('Action','preview','GroupDir',G, ...
            'CicadaRoot',root,'ReviewLogFile',reviewLog, ...
            'ScanKey',stagedKey, ...
            'StageDirectory',char(activeStage.StageDirectory));
        try
            candidates=cicada_group_review_exports(previewCfg.StageDirectory);
            if numel(candidates)>1
                [~,names,extensions]=cellfun(@fileparts,cellstr(candidates), ...
                    'UniformOutput',false);
                displayNames=strcat(names,extensions);
                [idx,ok]=listdlg('ListString',displayNames, ...
                    'SelectionMode','single','PromptString', ...
                    'Choose the exact saved FSLeyes labels to approve:', ...
                    'ListSize',[420 160]);
                if ~ok,return;end
                previewCfg.FSLeyesExport=char(candidates(idx));
            elseif numel(candidates)==1
                previewCfg.FSLeyesExport=char(candidates(1));
            end
            preview=cicada_group_review_stage(previewCfg);
        catch ME
            errordlg(sprintf('Cannot preview staged classifications:\n%s',ME.message), ...
                'CICADA review not approved');
            return
        end
        if ~isfield(preview,'ChangedCount'),return;end
        source=char(preview.ProposedSource); % actual source chosen by guarded helper
        if strcmp(source,'FSLeyes')
            % Pin the selected path even if discovery was automatic.
            previewCfg.FSLeyesExport=char(preview.ReviewInputFile);
            [~,nm,ext]=fileparts(preview.ReviewInputFile);
            source=sprintf('FSLeyes (%s%s)',char(nm),char(ext));
        else
            source='CSV (no FSLeyes export selected; check that you saved labels)';
        end
        nChanged=preview.ChangedCount;
        if nChanged>0
            % Display the exact IC directions before an explicit commit.
            proposed=preview.Proposed;
            examples=strings(min(height(proposed),10),1);
            for j=1:numel(examples)
                examples(j)=sprintf('IC %d: %s -> %s',proposed.IC(j), ...
                    local_class_name(proposed.AutoSignalLabel(j)), ...
                    local_class_name(proposed.ProposedSignalLabel(j)));
            end
            if height(proposed)>10
                examples(end+1)=sprintf('...and %d more ICs',height(proposed)-10);
            end
            details=strjoin(cellstr(examples),newline);
            disposition=sprintf(['%d IC classification changes are proposed.\n', ...
                'Manual CICADA processing will remain PENDING after approval.'],nChanged);
        else
            details='No IC labels differ from the original Auto classifications.';
            disposition=['Existing Auto labels will be explicitly accepted. ', ...
                'No Manual checker or Manual cleaning will be created.'];
        end
        % The reviewer ID is remembered only in this dashboard session.
        % First review prompts for ID; later reviews can approve directly.
        entries={char(lastReviewer),''};
        if strlength(lastReviewer)==0
            entries=inputdlg({'Reviewer identifier (required, remembered this session):', ...
            'Review rationale / notes (optional):'}, ...
            sprintf('Finish review: %s',stagedKey),[1 70;3 70], ...
            {char(lastReviewer),''});
        end
        if isempty(entries),return;end
        reviewer=strtrim(entries{1});
        if isempty(reviewer)
            errordlg('Reviewer identifier is required. Nothing was committed.', ...
                'CICADA review not approved');return
        end
        % Detailed preview is the approval dialog, not another prerequisite.
        if isfield(activeStage,'DiscretionaryReview') && ...
                activeStage.DiscretionaryReview
            disposition=sprintf(['DISCRETIONARY / NOT AUTOMATICALLY FLAGGED\n', ...
                'Reason: %s\n\n%s'], ...
                char(activeStage.DiscretionaryReason),disposition);
        end
        if isfield(activeStage,'ReReview') && activeStage.ReReview
            disposition=sprintf(['RE-REVIEW OF PREVIOUS AUTO ACCEPTANCE\n', ...
                'Reason: %s\nEarlier decision is retained in the audit history.\n\n%s'], ...
                char(activeStage.ReReviewReason),disposition);
        end
        while true
            prompt=sprintf(['Scan: %s\nSource: %s\nReviewer: %s\n\n%s\n\n%s\nNotes: %s\n\n', ...
                'Approve & next writes an audited human review decision.\n', ...
                'Closing FSLeyes or saving a CSV never does.'], ...
                stagedKey,source,reviewer,disposition,details,entries{2});
            decision=questdlg(prompt,'Review proposed classifications', ...
                'Approve & next','Edit notes / ID','Cancel','Cancel');
            if strcmp(decision,'Edit notes / ID')
                edited=inputdlg({'Reviewer identifier (required):','Optional notes:'}, ...
                    'Edit review evidence',[1 70;3 70],{reviewer,entries{2}});
                if isempty(edited),continue;end
                if isempty(strtrim(edited{1})),continue;end
                entries=edited;reviewer=strtrim(entries{1});
            elseif strcmp(decision,'Approve & next')
                break
            else
                return
            end
        end
        commitCfg=previewCfg;
        commitCfg.Action='commit';
        commitCfg.ReviewerID=reviewer;
        commitCfg.ReviewNotes=entries{2};
        commitCfg.ConfirmCommit=true;
        commitCfg.ConfirmManualChanges=(nChanged>0);
        commitCfg.ExpectedProposalFingerprint=char(preview.ProposalFingerprint);
        try
            approved=cicada_group_review_stage(commitCfg);
            assert(isfield(approved,'Committed') && approved.Committed, ...
                'Review finalizer did not confirm a committed decision.');
        catch ME
            errordlg(sprintf(['Review NOT confirmed as committed:\n%s\n\n', ...
                'Keep the stage folder and inspect the authoritative log ', ...
                'before attempting recovery.'],ME.message), ...
                'CICADA review needs attention');
            return
        end
        setappdata(fig,'CICADA_LastCommittedReview',approved);
        lastReviewer=string(reviewer);
        lastReviewStatus=sprintf('APPROVED: %s (%d label changes)',stagedKey,nChanged);
        activeStage=[];
        hadShortlist=~isempty(shortlistOrder);
        % Only advance the temporary shortlist after a verified commit.
        % Group QC flags / selected images are NOT changed by approval.
        [present,idx]=ismember(string(stagedKey),scanKeys);
        if present
            completedHere(idx)=true;
            pos=find(shortlistOrder==idx,1);
            if ~isempty(pos)
                shortlistOrder(pos)=[];
                if isempty(shortlistOrder)
                    selectedIndex=NaN;
                else
                    selectedIndex=shortlistOrder(min(pos,numel(shortlistOrder)));
                end
            end
        end
        % Without a shortlist, focus the next pending flagged acquisition.
        % Auto-open only when the explicit session control is enabled.
        if isempty(shortlistOrder)
            try
                pending=cicada_group_review_queue(struct('GroupDir',G, ...
                    'CicadaRoot',root,'ReviewLogFile',reviewLog),false);
                nextKey=string(pending.Pending.scan_key);
                [tf,nextIdx]=ismember(nextKey,scanKeys);
                candidate=find(tf,1);
                if isempty(candidate)
                    selectedIndex=NaN;
                else
                    selectedIndex=nextIdx(candidate);
                end
            catch ME
                warning('CICADA:QCDashboard:Advance', ...
                    'Could not select next pending review: %s',ME.message);
                selectedIndex=NaN;
            end
        end
        update_shortlist();
        % Confirmation is shown in dashboard status; no extra popup.
        % Do not expand a finished shortlist into the full flagged queue.
        % Starting the next stage is NOT approval; every new stage still
        % goes through the existing source and discretionary-review guards.
        if autoAdvance && (~hadShortlist || ~isempty(shortlistOrder)) && ...
                ~isnan(selectedIndex) && strcmp(get(editButton,'Enable'),'on')
            % Avoid invoking FINISH recursively; activeStage is empty here.
            open_editable_review([],[]);
        end
    end

end

function name=local_class_name(label)
if isequal(label,1)
    name='Signal';
elseif isequal(label,0)
    name='Noise';
else
    error('Unexpected IC label in review preview.');
end
end

function x=local_binary(v,name)
if islogical(v)
    x=v(:);
elseif isnumeric(v)
    assert(all(isfinite(v(:)) & ismember(v(:),[0 1])), ...
        'Invalid binary values in %s.',name);
    x=logical(v(:));
else
    s=lower(strip(string(v(:))));
    assert(all(ismember(s,["true","false","0","1"])), ...
        'Invalid binary values in %s.',name);
    x=(s=="true" | s=="1");
end
end

function s=local_yesno(v)
if v, s='yes'; else, s='no'; end
end

function quoted=local_shell_quote(value)
% POSIX single-quote a source path; safe with spaces/metacharacters.
s=char(value);
quoted=[char(39),strrep(s,char(39), ...
    [char(39),char(34),char(39),char(34),char(39)]),char(39)];
end
