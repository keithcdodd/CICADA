function R = cicada_task_filter_joint_stream(A, multiplicity)
% Development prototype: joint detrending/filter compatibility and conditional
% OLS recovery benchmark. No image I/O or IC classification. Not a validated
% final selection rule, not a covariance-aware inference engine.
% A: verified acquisition structures (Key, TR, Models) from existing advisor.
assert(isstruct(A) && ~isempty(A) && all(isfield(A,{'Key','TR','Models'})));
keys=string({A.Key}); assert(numel(unique(keys))==numel(A) && all(strlength(keys)>0));
if nargin<2, multiplicity=ones(1,numel(A)); end
multiplicity=double(multiplicity(:).');
assert(numel(multiplicity)==numel(A) && all(isfinite(multiplicity) & multiplicity>=1 & multiplicity==floor(multiplicity)));
trs=double([A.TR]); assert(all(isfinite(trs) & trs>0));
nyq=min(1./(2*trs));
N=reshape(arrayfun(@(a) size(a.Models(1).X,1),A),1,[]);
assert(all(N>=16),'Short acquisitions require separate validation.');
% Finite common grid. Do not silently clamp a passband or treat a filter
% at Nyquist as low-pass. Lower cutoff period must fit every acquisition.
lo=[.002 .004 .005 .006 .008 .010];
lo=lo(lo<nyq & lo>=1/min(N.*trs));
hi=[.05 .08 .10 .12 .15 .18 .20]; hi=hi(hi<nyq);
C={};
for p=0:5
    C(end+1,:)={sprintf('d%d_none',p),p,'none',0,NaN}; %#ok<AGROW>
    for h=hi
        C(end+1,:)={sprintf('d%d_lp_%g',p,h),p,'lowpass',0,h}; %#ok<AGROW>
    end
    for l=lo
        C(end+1,:)={sprintf('d%d_hp_%g',p,l),p,'highpass',l,NaN}; %#ok<AGROW>
        for h=hi(hi>l)
            C(end+1,:)={sprintf('d%d_bp_%g_%g',p,l,h),p,'bandpass',l,h}; %#ok<AGROW>
        end
    end
end
% Explicit stress-test mixture weights, not measured probabilities. White
% noise floor prevents a rank-deficient pure nuisance scenario from making
% relative regret ill-defined. All centered factors have equal trace.
weights=[.25 .50 .75];
scenarioNames="white";
for name=["AR2s","AR6s","drift2","drift3","drift4","slow","fast","mixed"]
    for w=weights, scenarioNames(end+1)=name+"_"+string(w); end %#ok<AGROW>
end
S=numel(scenarioNames); K=size(C,1); B=sum(arrayfun(@(a) numel(a.Models),A));
% Stream one candidate per acquisition geometry, rather than retaining
% every N-by-N operator. Factors and their transformed versions are reused
% across all unique models of that geometry. A conservative workspace guard
% remains: this is not an unlimited long/high-resolution-run engine.
pairs=unique([N(:),trs(:)],'rows','stable');
assert(8*(32*max(N)^2+K*(B+numel(A))*S+12*K*B)<=512*1024^2, ...
    'Estimated dense workspace exceeds prototype budget; no assessment generated.');
nuisanceRetained=nan(K,numel(A),S);
risk=nan(K,B,S); total=nan(K,B); vs2=nan(K,B); inc=nan(K,B); amp=nan(K,B); dist=nan(K,B);
valid=false(K,B); eligible=false(K,B); modelKey=strings(B,1); tier=strings(B,1);
ref=nan(B,1); modelMultiplicity=nan(B,1); modelAcquisition=nan(B,1);
Q=cell(B,1); ranks=nan(B,1); canonicalRank=nan(numel(A),1); b0=0;
for a=1:numel(A)
    M=A(a).Models; n=N(a);
    assert(sum(string({M.Tier})=="canonical")==1 && string(M(1).Tier)=="canonical");
    assert(numel(unique(string({M.Name})))==numel(M));
    assert(all(ismember(string({M.Tier}),["canonical","hrf_sensitivity","hrf_stress","neural_stress"])));
    for m=1:numel(M)
        j=b0+m; x=double(M(m).X);
        assert(isreal(x) && all(isfinite(x(:))) && size(x,1)==n);
        rawNorm=vecnorm(x,2,1); x=x-mean(x,1); sc=vecnorm(x,2,1);
        keep=sc>max(size(x))*eps*rawNorm; assert(any(keep),'No nonconstant design.');
        [u,s,~]=svd(x(:,keep)./sc(keep),'econ'); ranks(j)=sum(diag(s)>max(size(x))*eps*s(1,1));
        Q{j}=u(:,1:ranks(j)); modelKey(j)=keys(a)+" / "+string(M(m).Name); tier(j)=string(M(m).Tier);
        modelMultiplicity(j)=multiplicity(a); modelAcquisition(j)=a;
        if m==1, canonicalRank(a)=ranks(j); end
    end
    b0=b0+numel(M);
end
for g=1:size(pairs,1)
    n=pairs(g,1); tr=pairs(g,2); ids=find(N==n & trs==tr);
    js=find(ismember(modelAcquisition,ids)); I=eye(n); D=cell(6,1);
    for p=0:5
        evalc('[d,~,info]=cicada_temporal_transform(I,tr,[],p);');
        assert(info.detrend_degree==p && ~info.filtered); D{p+1}=d-mean(d,1);
    end
    factors=nuisanceFactors(n,tr,D{1});
    R2=cell(B,1); hasRef=false(B,1);
    for j=js(:).'
        if ranks(j)~=canonicalRank(modelAcquisition(j)), continue; end
        d2=D{3}*Q{j}; s2=svd(d2); ref(j)=100*min(s2)^2;
        hasRef(j)=min(s2)>max(size(d2))*eps;
        if hasRef(j), [~,R2{j}]=qr(d2,0); end
    end
    for c=1:K
        p=C{c,2}; mode=C{c,3}; l=C{c,4}; h=C{c,5};
        if strcmp(mode,'none')
            L=D{p+1};
        else
            if strcmp(mode,'highpass'), h=1/(2*tr); end
            fp=[l h];
            evalc('[z,~,info]=cicada_temporal_transform(I,tr,fp,p);');
            assert(info.detrend_degree==p && info.filtered && ~info.cutoff_clamped_low && ~info.cutoff_clamped_high && ~info.short_run_low_cutoff_warning);
            L=z-mean(z,1);
        end
        LF=cellfun(@(f) L*f,factors,'UniformOutput',false);
        energy=cellfun(@(f) norm(f,'fro')^2/(n-1),LF);
        v=energy(1);
        for f=2:numel(factors), v=[v (1-weights)*energy(1)+weights*energy(f)]; end %#ok<AGROW>
        nuisanceRetained(c,ids,:)=repmat(reshape(v,1,1,[]),1,numel(ids),1);
        for j=js(:).'
            if ranks(j)~=canonicalRank(modelAcquisition(j)), continue; end
            q=Q{j}; d=D{p+1}*q; z=L*q;
            sd=svd(d); sz=svd(z); total(c,j)=100*min(sz)^2;
            if min(sd)<=max(size(d))*eps || min(sz)<=max(size(z))*eps, continue; end
            [~,rd]=qr(d,0); si=svd(z/rd);
            inc(c,j)=100*min(si)^2; amp(c,j)=100*max(si)^2;
            dist(c,j)=100*norm((z-d)/rd,2);
            if hasRef(j), vs2(c,j)=100*min(svd(z/R2{j}))^2; end
            % Same matched OLS risk, with multiplication associated as
            % pinv(z)*(L*factor) rather than (pinv(z)*L)*factor.
            W=pinv(z); base=norm(W*LF{1},'fro')^2/ranks(j);
            v=base;
            for f=2:numel(factors)
                alt=norm(W*LF{f},'fro')^2/ranks(j);
                v=[v (1-weights)*base+weights*alt]; %#ok<AGROW>
            end
            risk(c,j,:)=reshape(v,1,1,[]);
            valid(c,j)=all(isfinite(v) & v>0);
            eligible(c,j)=valid(c,j) && hasRef(j) && vs2(c,j)>=95-1e-8 && ...
                inc(c,j)>=95-1e-8 && amp(c,j)<=105+1e-8 && dist(c,j)<=10+1e-8;
        end
    end
    clear LF L D factors I z d
end
ok=all(valid,2); pass=all(eligible,2); score=nan(K,1); meanRegret=nan(K,1); diagnosticScore=nan(K,1);
if any(pass)
    best=min(risk(pass,:,:),[],1); % scenario oracle restricted to screened candidates
    diagnosticScore(ok)=max(reshape(risk(ok,:,:)./best,sum(ok),[]),[],2);
    regret=risk(pass,:,:)./best;
    score(pass)=max(reshape(regret,sum(pass),[]),[],2);
    meanRegret(pass)=sum(sum(regret.*reshape(modelMultiplicity,1,[],1),3),2)/(sum(modelMultiplicity)*S);
end
baseIdx=find(strcmp(C(:,1),'d2_none')); baselineRatio=nan(K,1);
if ok(baseIdx)
    baselineRatio(ok)=max(reshape(risk(ok,:,:)./risk(baseIdx,:,:),sum(ok),[]),[],2);
end
T=cell2table(C,'VariableNames',{'Setting','Degree','Mode','LowHz','HighHz'});
T.Setting=string(T.Setting); T.Mode=string(T.Mode);
T.AllValid=ok; T.Compatible=pass; T.MinTotalEnergy=min(total,[],2,'includenan');
T.MinEnergyVsQuadratic=min(vs2,[],2,'includenan'); T.MinIncrementalEnergy=min(inc,[],2,'includenan');
T.MaxIncrementalEnergy=max(amp,[],2,'includenan'); T.MaxIncrementalDistortion=max(dist,[],2,'includenan');
T.WorstScenarioRegret=score; T.MeanScenarioRegret=meanRegret; T.WorstRiskRatioVsQuadratic=baselineRatio;
T.DiagnosticWorstScenarioRegret=diagnosticScore;
T.IsFiltered=T.Mode~="none";
% Positive suppression means less modeled nuisance energy; negative means
% amplification. Min is the worst across runs and covariance scenarios.
suppression=100*(1-nuisanceRetained);
T.MinNuisanceSuppressionPct=min(reshape(suppression,K,[]),[],2);
T.MeanNuisanceSuppressionPct=sum(sum(suppression.*reshape(multiplicity,1,[],1),3),2)/(sum(multiplicity)*S);
T.MaxNuisanceSuppressionPct=max(reshape(suppression,K,[]),[],2);
T.NearOptimal=false(K,1); T.RegretAboveBestPct=nan(K,1);
T.DiagnosticRegretAboveBestPct=nan(K,1);
% Model-dependent, provisional 1% tolerance on worst-regret score.
% Prefer maximum guaranteed modeled nuisance suppression in this set.
nearTolerancePct=1;
if any(pass)
    bestScore=min(score(pass));
    T.RegretAboveBestPct(pass)=100*(score(pass)/bestScore-1);
    T.DiagnosticRegretAboveBestPct(ok)=100*(diagnosticScore(ok)/bestScore-1);
    T.NearOptimal=pass & T.RegretAboveBestPct<=nearTolerancePct+1e-10;
end
T=sortrows(T,{'Compatible','WorstScenarioRegret','IsFiltered','Degree'},{'descend','ascend','ascend','ascend'});
R=struct('Summary',T,'Risk',risk,'RiskSettings',string(C(:,1)),'ModelKeys',modelKey,'Tier',tier, ...
    'Scenarios',scenarioNames,'ReferenceEnergy',ref,'ScenarioWeights',weights,'NuisanceRetained',nuisanceRetained,'NuisanceScanKeys',keys, ...
    'NearTolerancePct',nearTolerancePct,'Version',"joint_stream_development_v0.4");
R.FullHRFSensitivityCoverage=all(arrayfun(@(a) sum(string({a.Models.Tier})=="hrf_sensitivity")==2,A));
R.SuggestedSetting="";
R.RiskBestSetting=""; R.NuisanceRankedNearOptimal=T([],:);
if any(pass)
    R.RiskBestSetting=T.Setting(1);
    R.NuisanceRankedNearOptimal=sortrows(T(T.NearOptimal,:), ...
        {'MinNuisanceSuppressionPct','WorstScenarioRegret','IsFiltered','Degree','Setting'}, ...
        {'descend','ascend','ascend','ascend','ascend'});
    if R.FullHRFSensitivityCoverage
        R.SuggestedSetting=R.NuisanceRankedNearOptimal.Setting(1);
    end
end
R.Summary.IsSuggested=R.Summary.Setting==R.SuggestedSetting;
[found,idx]=ismember(R.NuisanceRankedNearOptimal.Setting,R.Summary.Setting); assert(all(found));
R.NuisanceRankedNearOptimal=R.Summary(idx,:);
R.AcquisitionMultiplicity=multiplicity; R.ModelMultiplicity=modelMultiplicity;
R.Execution=struct('UniqueDesigns',numel(A),'Acquisitions',sum(multiplicity), ...
    'UniqueGeometries',size(pairs,1),'UniqueModelEvaluations',K*B, ...
    'UncachedModelEvaluations',K*sum(modelMultiplicity));
R.Note="Provisional maximization of worst-case modeled nuisance-energy suppression among compatible candidates within 1% of best worst-scenario OLS regret. No automatic application; not optimal for measured BOLD or GLS. All model scenarios are stress tests, not population probabilities.";
end

function F=nuisanceFactors(n,tr,J)
% Equal centered expected variance (trace n-1) before mixing.
t=(0:n-1)'*tr; u=linspace(-1,1,n)';
normalize=@(x) x*sqrt((n-1)/sum(x(:).^2));
F={J};
for tau=[2 6]
    C=exp(-abs(t-t')/tau); F{end+1}=normalize(J*chol(C,'lower')); %#ok<AGROW>
end
[P,~]=qr([ones(n,1) u u.^2 u.^3 u.^4],0);
for p=2:4, F{end+1}=normalize(P(:,2:p+1)); end %#ok<AGROW>
% Slow modes include nonpolynomial drift. Fast modes are restricted to
% sampled frequencies, not assumed to be uniquely nonneuronal.
nyq=1/(2*tr); slow=[.002 .004 .008 .012]; slow=slow(slow<nyq);
fast=linspace(.4*nyq,.95*nyq,6);
if isempty(slow), slow=nyq/4; end
Fs=normalize(J*[sin(2*pi*t*slow) cos(2*pi*t*slow)]);
Fh=normalize(J*[sin(2*pi*t*fast) cos(2*pi*t*fast)]);
F{end+1}=Fs; F{end+1}=Fh;
F{end+1}=[F{4} Fs Fh]/sqrt(3);
end
