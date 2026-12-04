function [fig,V]=cicada_task_filter_frontier_decision(D,outputFile)
% Decision-first aligned comparisons; same shortlist as frontier overview.
% D is frontier diagnostics struct OR directory containing its saved CSV.
% No reassessment, image reads, selection changes or hashing.
if isstruct(D)
    T=D.Candidates; policy=string(D.ExistingPolicySuggestion);
    riskbest=string(D.UnrestrictedRiskBest);
    P=cicada_task_filter_profiles(D);
else
    T=readtable(fullfile(string(D),'candidate_decision_diagnostics.csv'),'TextType','string');
    policy=string(T.Setting(asflag(T.IsSuggested)));
    assert(numel(policy)<=1,'Multiple saved suggestions.');
    if isempty(policy), policy=""; end
    riskbest="";
    P=table();
    if isfile(fullfile(string(D),'profiles.csv')), P=readtable(fullfile(string(D),'profiles.csv'),'TextType','string'); end
end
T.Setting=string(T.Setting); T.Mode=string(T.Mode);
assert(numel(unique(T.Setting))==height(T),'Duplicate candidate IDs.');
ok=asflag(T.AllValid)&isfinite(T.MinNuisanceSuppressionPct)&isfinite(T.MinTotalEnergy)&isfinite(T.WorstRiskRatioVsQuadratic)&T.WorstRiskRatioVsQuadratic>0;
assert(any(ok),'No valid candidates with finite quadratic-reference comparisons.');
T=T(ok,:); T.RefFront=asflag(T.ReferencePareto2);
if strlength(riskbest)==0
    S=sortrows(T(isfinite(T.AllValidRegret),:),{'AllValidRegret','Setting'}); assert(~isempty(S)); riskbest=S.Setting(1);
end
if strlength(policy)>0 && any(T.Setting==policy)
    anchor=T(T.Setting==policy,:); anchorName="Balanced (conditional policy)";
else
    policy=""; anchor=T(T.Setting==riskbest,:); anchorName="Diagnostic reference (no suggestion)";
end
assert(height(anchor)==1,'Missing comparison anchor.');
T.BenefitDistance=abs(T.MinNuisanceSuppressionPct-anchor.MinNuisanceSuppressionPct);
T=sortrows(T,{'BenefitDistance','WorstRiskRatioVsQuadratic','Setting'});
ids=unique([anchor.Setting; riskbest; T.Setting(T.Degree==0&T.Mode=="none"); T.Setting(T.Degree==2&T.Mode=="none"); T.Setting(T.Degree==anchor.Degree&T.Mode=="none")],'stable');
% Compare like filter modes at similar suppression across polynomial degrees.
for p=unique(T.Degree).'
    q=T(T.Degree==p&T.Mode==anchor.Mode,:);
    if ~isempty(q), ids(end+1,1)=q.Setting(1); end %#ok<AGROW>
end
% Compare other filter types at similar suppression, including HP and BP.
for m=["highpass","bandpass","lowpass"]
    if m==anchor.Mode, continue; end
    q=T(T.Mode==m,:); if ~isempty(q), ids(end+1,1)=q.Setting(1); end %#ok<AGROW>
end
% Add one less and two more restrictive same-degree LP neighbors. For other
% modes, do not imply a unique ordering of cutoff combinations.
if anchor.Mode=="lowpass"
    q=sortrows(T(T.Degree==anchor.Degree&T.Mode=="lowpass",:),'HighHz','descend');
    at=find(q.Setting==anchor.Setting); ids=[ids;q.Setting(max(1,at-1):min(height(q),at+2))];
end
% Show the historical degree at the anchor and adjacent less restrictive LP.
if anchor.Mode=="lowpass"
    q=sortrows(T(T.Degree==2&T.Mode=="lowpass",:),'HighHz','descend');
    j=find(q.HighHz==anchor.HighHz,1);
    if ~isempty(j), ids=[ids;q.Setting(max(1,j-1):j)]; end
end
if ~isempty(P), ids=[ids;P.Setting]; end
V=sortrows(T(ismember(T.Setting,ids),:),{'MinNuisanceSuppressionPct','WorstRiskRatioVsQuadratic','Setting'});
V.Reason=repmat("Matched-benefit comparison",height(V),1);
V.Reason(V.Setting==riskbest)="Unrestricted risk-best diagnostic";
V.Reason(V.Mode=="none")="No-filter reference";
if anchor.Mode=="lowpass"
    V.Reason(V.Degree==anchor.Degree&V.Mode=="lowpass")="Same-degree low-pass comparison";
end
V.Reason(V.Setting==anchor.Setting)=anchorName;
V.Profile=strings(height(V),1);
if ~isempty(P)
    [hit,ix]=ismember(V.Setting,P.Setting); V.Profile(hit)=P.Profile(ix(hit));
end
% Decision-first layout. The 50% MSE cap is visual only.
fig=figure('Color','w','Position',[30 40 1850 1000], ...
    'Name','CICADA | Compare temporal-processing choices');
colors=[.47 .50 .54; .23 .47 .72; .25 .63 .68; .06 .47 .39; .70 .43 .19; .53 .37 .67];
col=colors(4,:); n=height(V);
labels=strings(n,1); for i=1:n, labels(i)=localLabel(V(i,:)); if strlength(V.Profile(i))>0, labels(i)=labels(i)+" ["+V.Profile(i)+"]"; end; end
values={V.MinNuisanceSuppressionPct,100*(V.WorstRiskRatioVsQuadratic-1), ...
    100-V.MinTotalEnergy,100-V.MinIncrementalEnergy,V.MaxIncrementalDistortion};
headers={{'Nuisance removed','minimum (%) - higher'}, ...
    {'Worst MSE increase','vs. quadratic (%) - lower'}, ...
    {'Total task energy','lost (%) - lower'}, ...
    {'Additional filter','energy loss (%) - lower'}, ...
    {'Additional filter','waveform change (%) - lower'}};
left=.245; width=.128; gap=.021; cap=50;
for j=1:5
    a=axes(fig,'Position',[left+(j-1)*(width+gap) .15 width .62]); hold(a,'on');
    v=values{j}; q=v; if j==2, q=min(q,cap); end
    lo=min([0;q]); hi=max([1;q]); span=hi-lo;
    xlo=lo-.07*span; xhi=hi+.30*span;
    if j==2, xhi=max(xhi,65); end
    xlim(a,[xlo xhi]);
    k=find(V.Setting==anchor.Setting);
    patch(a,[xlo xhi xhi xlo],[k-.45 k-.45 k+.45 k+.45],col, ...
        'FaceAlpha',.09,'EdgeColor','none','HandleVisibility','off');
    for i=1:n
        c=colors(V.Degree(i)+1,:);
        plot(a,[0 q(i)],[i i],'-','Color',c,'LineWidth',1.5);
        m='o'; if j==2&&v(i)>cap, m='>'; end
        sz=32; weight='normal'; if i==k, sz=65; weight='bold'; end
        scatter(a,q(i),i,sz,c,m,'filled');
        z=v(i); if abs(z)<.005, z=0; end
        if abs(z)>=100, txt=sprintf('%.1f',z); else, txt=sprintf('%.2f',z); end
        text(a,q(i)+.025*(xhi-xlo),i,txt,'FontSize',8, ...
            'FontWeight',weight,'VerticalAlignment','middle');
    end
    ylim(a,[.5 n+.5]); set(a,'YDir','reverse','YTick',1:n,'FontSize',9);
    if j==1, yticklabels(a,labels); else, yticklabels(a,[]); end
    if j==2
        xticks(a,0:10:50); xlabel(a,'>50% shown at edge','FontSize',8);
    end
    xline(a,0,':','HandleVisibility','off'); grid(a,'on'); box(a,'off');
    title(a,headers{j},'FontSize',10);
end
annotation(fig,'textbox',[.045 .91 .94 .07],'String', ...
    {'CICADA | Compare temporal-processing choices', ...
    sprintf('%s: %s',anchorName,localLabel(anchor))}, ...
    'EdgeColor','none','Interpreter','none','FontSize',15,'FontWeight','bold');
annotation(fig,'textbox',[.045 .81 .94 .075],'String', ...
    {'Rows ordered by minimum nuisance suppression. Read left to right: benefit, estimation cost, total and incremental waveform costs.', ...
    'Total loss compares degrees; the final two columns isolate additional frequency filtering. No unique global elbow established.', ...
    'Balanced uses the documented preservation and 1% regret policy; aggressive may be outside that policy. Review the costs before choosing.'}, ...
    'EdgeColor','none','Interpreter','none','FontSize',10);
annotation(fig,'textbox',[.045 .015 .94 .09],'String', ...
    {'Modeled quantities, not measured BOLD signal or noise. MSE = mean squared task-coefficient error; 0% means equal to quadratic alone.', ...
    'MSE above 50% shown at the edge with an arrow and full numeric label. This display limit does not affect selection.', ...
    'Nuisance and total energy relative to mean removal; additional filter effects relative to same-degree detrending alone. No settings applied.'}, ...
    'EdgeColor','none','FontSize',9,'Color',[.25 .29 .33]);
if nargin>1 && strlength(string(outputFile))>0, exportgraphics(fig,outputFile,'Resolution',160); end
end
function b=asflag(x)
if islogical(x)||isnumeric(x), b=logical(x); else, b=ismember(lower(string(x)),["true","1"]); end
end
function s=localLabel(q)
if q.Degree==0, s="Mean removal"; else, s="Degree "+q.Degree; end
switch q.Mode
    case "none", s=s+" / none";
    case "lowpass", s=s+sprintf(' / LP %.3g',q.HighHz);
    case "highpass", s=s+sprintf(' / HP %.3g',q.LowHz);
    case "bandpass", s=s+sprintf(' / BP %.3g-%.3g',q.LowHz,q.HighHz);
end
end
