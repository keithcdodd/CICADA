function fig=cicada_task_filter_frontier_figure(D,outputFile)
% Diagnostic figure, never a selection. Shared x axis uses actual benefit,
% not equally spaced cutoff labels. All degrees/filters on global panel.
T=D.Candidates; pick=T(T.Setting==D.ExistingPolicySuggestion,:);
if isempty(pick), pick=T(T.Setting==D.UnrestrictedRiskBest,:); end
p=pick.Degree; V=T(T.AllValid&T.Degree==p&ismember(T.Mode,["none","lowpass"]),:);
% Limit local view to nearby options; complete grid remains in global view/CSV.
V=sortrows(V,'MinNuisanceSuppressionPct');
[~,at]=min(abs(V.MinNuisanceSuppressionPct-pick.MinNuisanceSuppressionPct));
V=V(unique([1, max(1,at-2):min(height(V),at+3)]),:); x=V.MinNuisanceSuppressionPct;
lab = string(compose('%.2f',V.HighHz));
lab(V.Mode=="none") = "None";
fig=figure('Color','w','Position',[60 60 1400 960],'Name','CICADA | frontier diagnostics');
tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(1,[3 1]); hold(ax,'on');
ok=T.AllValid & isfinite(T.WorstRiskRatioVsQuadratic); scatter(ax,T.MinNuisanceSuppressionPct(ok),T.WorstRiskRatioVsQuadratic(ok),18,[.67 .69 .72],'filled');
q=T(T.ReferencePareto2,:); q=sortrows(q,'MinNuisanceSuppressionPct'); plot(ax,q.MinNuisanceSuppressionPct,q.WorstRiskRatioVsQuadratic,'o-','LineWidth',1.3);
if ~isempty(pick)&&isfinite(pick.WorstRiskRatioVsQuadratic), scatter(ax,pick.MinNuisanceSuppressionPct,pick.WorstRiskRatioVsQuadratic,90,[.06 .48 .40],'filled'); end
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Minimum modeled nuisance removed (%)'); ylabel(ax,'Worst coefficient MSE / quadratic'); title(ax,'All valid degrees and filters | 2-objective frontier');
axesList=gobjects(3,1);
for j=1:3
    a=nexttile(2*j); axesList(j)=a; hold(a,'on');
    if j==1
        y=100*(V.WorstRiskRatioVsQuadratic-1); plot(a,x,y,'o-','LineWidth',1.7); ylabel(a,'Worst MSE increase (%)'); title(a,sprintf('Degree %d | nearby low-pass alternatives',p));
    elseif j==2
        plot(a,x,100-V.MinIncrementalEnergy,'o-','LineWidth',1.7); plot(a,x,V.MaxIncrementalDistortion,'s--','LineWidth',1.4); ylabel(a,'Additional change (%)'); legend(a,{'Energy loss','Waveform distortion'},'Location','northwest');
    else
        z=D.PairedLowpass; [found,ix]=ismember(V.Setting,z.To); y=nan(height(V),1); med=y; y(found)=z.MaxPairedMSEChangePct(ix(found)); med(found)=z.MedianPairedMSEChangePct(ix(found));
        plot(a,x,y,'o-','LineWidth',1.7); plot(a,x,med,'s--','LineWidth',1.4); ylabel(a,'Paired MSE change (%)'); legend(a,{'Worst','Median'},'Location','northwest'); xlabel(a,'Nominal low-pass cutoff (Hz); spacing = nuisance removed');
    end
    if strlength(D.ExistingPolicySuggestion)>0, xline(a,pick.MinNuisanceSuppressionPct,':','Policy reference','Color',[.06 .48 .40]); end
    grid(a,'on'); if numel(x)>1 && all(diff(x)>0), xticks(a,x); xticklabels(a,lab); end
end
linkaxes(axesList,'x');
sgtitle(fig,{'CICADA | Temporal-processing trade-offs',sprintf('Existing policy: %s | unrestricted OLS risk best: %s | stable knee: %d',D.ExistingPolicySuggestion,D.UnrestrictedRiskBest,D.StableKnee), ...
    'Hypothetical models; no new settings selected. Right-hand ticks identify nominal low-pass cutoffs (Hz).'},'Interpreter','none','FontSize',14);
if nargin>1&&strlength(string(outputFile))>0, exportgraphics(fig,outputFile,'Resolution',160); end
end
