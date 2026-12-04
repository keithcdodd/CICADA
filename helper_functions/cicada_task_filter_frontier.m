function D=cicada_task_filter_frontier(R)
% Development decision diagnostics. Never modifies the existing suggestion.
% All-valid oracle, Pareto sets, policy sensitivity and paired comparisons.
T=R.Summary; T.Setting=string(T.Setting); T.Mode=string(T.Mode);
[found,ix]=ismember(T.Setting,string(R.RiskSettings)); assert(all(found)&&numel(unique(ix))==height(T));
V=R.Risk(ix,:,:); E=R.NuisanceRetained(ix,:,:); K=height(T);
ok=T.AllValid & all(reshape(isfinite(V)&V>0,K,[]),2) & all(reshape(isfinite(E),K,[]),2) & isfinite(T.MinTotalEnergy) & isfinite(T.MinNuisanceSuppressionPct);
assert(any(ok),'No valid risk estimates.');
assert(isequal(ok,T.AllValid),'Inconsistent valid-candidate diagnostics.');
B=T.MinNuisanceSuppressionPct; loss=100-T.MinTotalEnergy;
T.AllValidRegret=nan(K,1); T.AllValidRegret(ok)=robust(V,ok,1:size(V,3));
best=min(T.AllValidRegret(ok)); T.AboveAllValidBestPct=100*(T.AllValidRegret/best-1);
T.Pareto2=front([T.AllValidRegret,-B],ok); T.Pareto3=front([T.AllValidRegret,-B,loss],ok);
refok=ok & isfinite(T.WorstRiskRatioVsQuadratic);
T.ReferencePareto2=front([T.WorstRiskRatioVsQuadratic,-B],refok);
T.ReferencePareto3=front([T.WorstRiskRatioVsQuadratic,-B,loss],refok);
idsValid=find(ok); [~,id]=min(T.AllValidRegret(ok)); riskBest=T.Setting(idsValid(id));
% No tolerance is selected on behalf of the user. Display sensitivity only.
L=table();
for tol=[0 .1 .25 1 2 5 10 20 50 100]
    ix=find(ok & T.AboveAllValidBestPct<=tol+1e-9);
    a=sortrows(T(ix,:),{'MinNuisanceSuppressionPct','AllValidRegret','Setting'},{'descend','ascend','ascend'}); a=a(1,:);
    L=[L;table(tol,a.Setting,a.AllValidRegret,a.MinNuisanceSuppressionPct,a.MinTotalEnergy,'VariableNames',{'TolerancePct','Setting','Regret','Suppression','TotalRetention'})]; %#ok<AGROW>
end
P=table();
for p=unique(T.Degree).'
    ids=find(ok & T.Degree==p & ismember(T.Mode,["none","lowpass"]));
    hz=T.HighHz(ids); hz(T.Mode(ids)=="none")=Inf; [~,ord]=sort(hz,'descend'); ids=ids(ord);
    for i=2:numel(ids)
        a=ids(i-1); b=ids(i); dr=100*(V(b,:,:)./V(a,:,:)-1); dg=100*(E(a,:,:)-E(b,:,:));
        row=table(T.Setting(a),T.Setting(b),min(dr(:)),median(dr(:)),max(dr(:)),min(dg(:)),max(dg(:)),B(b)-B(a),T.AllValidRegret(b)-T.AllValidRegret(a), ...
            'VariableNames',{'From','To','MinPairedMSEChangePct','MedianPairedMSEChangePct','MaxPairedMSEChangePct','MinPairedNuisanceGainPP','MaxPairedNuisanceGainPP','DeltaWorstSuppressionPP','DeltaRobustScore'});
        P=[P;row]; %#ok<AGROW>
    end
end
% Chord knees are exploratory: normalized endpoint-dependent two-objective
% summary, not a calibrated selection algorithm. No positive interior knee = abstain.
names=string(R.Scenarios); names=names(:).'; white=names=="white";
sets={true(size(names)),white|startsWith(names,"AR"),white|startsWith(names,"drift")|startsWith(names,"slow"),white|startsWith(names,"fast")|startsWith(names,"mixed")};
labels=["all","white_AR","drift_slow","fast_mixed"]; H=table();
for f=1:numel(sets)
    ss=find(sets{f}); if isempty(ss), continue; end
    r=nan(K,1); r(ok)=robust(V,ok,ss); b=100*(1-max(reshape(E(:,:,ss),K,[]),[],2));
    ids=find(front([r,-b],ok)); [~,ord]=sort(b(ids)); ids=ids(ord);
    for frac=[.5 .75 1]
        ii=ids(b(ids)<=b(ids(1))+frac*(b(ids(end))-b(ids(1)))+1e-9);
        knee=""; score=NaN;
        if numel(ii)>=3 && (max(b(ii))-min(b(ii)))>1e-12 && (max(r(ii))-min(r(ii)))>1e-12
            x=(b(ii)-b(ii(1)))/(max(b(ii))-min(b(ii))); y=(r(ii)-r(ii(1)))/(max(r(ii))-min(r(ii)));
            [score,j]=max(x-y); if score>1e-9 && j>1 && j<numel(ii), knee=T.Setting(ii(j)); end
        end
        H=[H;table(labels(f),frac,knee,score,numel(ii),'VariableNames',{'ScenarioFamily','BenefitRangeFraction','Knee','ChordDistanceScore','FrontierCount'})]; %#ok<AGROW>
    end
end
stable=height(H)==12 && all(strlength(H.Knee)>0) && numel(unique(H.Knee))==1;
D=struct('Version',"frontier_decision_development_v0.1",'Candidates',T,'PairedLowpass',P,'ToleranceLadder',L,'KneeSensitivity',H, ...
    'UnrestrictedRiskBest',riskBest,'ExistingPolicySuggestion',string(R.SuggestedSetting),'StableKnee',stable,'NewSuggestion',"", ...
    'Note',"Exploratory decision diagnostics only. No new recommendation or processing applied. All-valid regret uses a scenario oracle across all valid candidates. Existing policy suggestion retains its original screen and reference. Pareto3 includes worst-direction total task energy loss, not a complete measure of fidelity. Paired summaries are not population probabilities.");
end
function r=robust(V,ok,ss)
a=V(ok,:,ss); best=min(a,[],1); r=max(reshape(a./best,sum(ok),[]),[],2);
end
function keep=front(C,ok)
keep=false(size(ok)); ix=find(ok & all(isfinite(C),2)); A=C(ix,:);
for i=1:numel(ix)
    keep(ix(i))=~any(all(A<=A(i,:)+1e-9,2)&any(A<A(i,:)-1e-9,2));
end
end
