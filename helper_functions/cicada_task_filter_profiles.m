function P=cicada_task_filter_profiles(D)
% Transparent policy reference and nearby illustrative trade-offs. Not an
% independent optimizer, and no forced elbow. All values are hypothetical.
T=D.Candidates; T.Setting=string(T.Setting); T.Mode=string(T.Mode);
P=table(strings(0,1),strings(0,1),strings(0,1),'VariableNames',{'Profile','Setting','Reason'});
if strlength(D.ExistingPolicySuggestion)==0, return; end
b=T(T.Setting==D.ExistingPolicySuggestion,:); assert(height(b)==1 && b.AllValid && b.Compatible);
valid=T.AllValid & isfinite(T.WorstRiskRatioVsQuadratic) & isfinite(T.MinNuisanceSuppressionPct);
% Compare the same degree and filter family first. Prefer the closest
% benefit with no worse reference MSE on the conservative side. For LP
% options require the cutoff to move in the expected direction. No forced
% alternative when no valid neighbor exists. Other modes: benefit ordered.
pool=T(valid & T.Degree==b.Degree & (T.Mode==b.Mode | T.Mode=="none"),:);
lo=pool.MinNuisanceSuppressionPct<b.MinNuisanceSuppressionPct-1e-8 & ...
    pool.WorstRiskRatioVsQuadratic<=b.WorstRiskRatioVsQuadratic+1e-8 & ...
    pool.MinTotalEnergy>=b.MinTotalEnergy-1e-8 & pool.MinIncrementalEnergy>=b.MinIncrementalEnergy-1e-8 & ...
    pool.MaxIncrementalDistortion<=b.MaxIncrementalDistortion+1e-8;
hi=pool.MinNuisanceSuppressionPct>b.MinNuisanceSuppressionPct+1e-8;
if b.Mode=="lowpass"
    lo=lo & (pool.Mode=="none" | pool.HighHz>b.HighHz);
    hi=hi & pool.Mode=="lowpass" & pool.HighHz<b.HighHz;
end
C=sortrows(pool(lo,:),{'MinNuisanceSuppressionPct','WorstRiskRatioVsQuadratic','Setting'},{'descend','ascend','ascend'});
H=sortrows(pool(hi,:),{'MinNuisanceSuppressionPct','WorstRiskRatioVsQuadratic','Setting'},{'ascend','ascend','ascend'});
if ~isempty(C), P(end+1,:)={"conservative",C.Setting(1),"Nearest less suppressive same-degree/family option with no worse reference MSE or listed fidelity metrics."}; end
P(end+1,:)={"balanced",b.Setting,"Existing provisional preservation and near-optimal regret policy; no unique optimum claimed."};
if ~isempty(H), P(end+1,:)={"aggressive",H.Setting(1),"Nearest more suppressive same-degree/family option; inspect added cost and policy status before selection."}; end
[~,i]=ismember(P.Setting,T.Setting);
P=[P,T(i,{'Degree','Mode','LowHz','HighHz','Compatible','NearOptimal','MinNuisanceSuppressionPct','WorstRiskRatioVsQuadratic','MinTotalEnergy','MinIncrementalEnergy','MaxIncrementalDistortion','AllValidRegret'})];
end
