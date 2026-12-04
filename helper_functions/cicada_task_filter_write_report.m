function cicada_task_filter_write_report(R,outDir,detail)
% Explicit new output directory only. No image data or large-file hashes.
if nargin<3, detail=true; end
if strlength(string(outDir))==0, return; end
assert(~isfolder(outDir)&&~isfile(outDir),'Refusing to overwrite output directory.');
mkdir(outDir);
% Save compact manifest, exact versioned assumptions and current input
% fingerprints. No dense temporal matrices or BOLD files persisted.
J=rmfield(R,{'Coverage','Assessment'}); if isfield(J,'Profiles'), J=rmfield(J,'Profiles'); end
J.Coverage=table2struct(R.Coverage);
writetable(R.Coverage,fullfile(outDir,'coverage.csv'));
if ~isempty(R.Assessment)
    A=R.Assessment;
    J.AssessmentVersion=A.Version; J.NearTolerancePct=A.NearTolerancePct;
    J.ScenarioNames=A.Scenarios; J.ScenarioWeights=A.ScenarioWeights;
    J.Screen=struct('MinEnergyVsQuadraticPct',95,'MinIncrementalEnergyPct',95, ...
        'MaxIncrementalEnergyPct',105,'MaxIncrementalDistortionPct',10);
    J.RiskBestSetting=A.RiskBestSetting; J.FullHRFSensitivityCoverage=A.FullHRFSensitivityCoverage;
    J.AssessmentNote=A.Note;
    J.DiagnosticRiskNote="DiagnosticWorstScenarioRegret compares every numerically valid candidate against the same scenario-wise minimum among compatible candidates. Incompatible candidates remain ineligible; diagnostic scores below the compatible optimum can occur. DiagnosticRegretAboveBestPct uses the best compatible robust score as denominator.";
    J.ModelKeys=A.ModelKeys; J.ModelTiers=A.Tier; J.ModelMultiplicity=A.ModelMultiplicity;
    J.CandidateSummary=table2struct(A.Summary);
    if any(A.Summary.AllValid)
        D=cicada_task_filter_frontier(A); P=cicada_task_filter_profiles(D);
        J.DecisionDiagnosticsVersion=D.Version; J.UnrestrictedRiskBest=D.UnrestrictedRiskBest;
        J.StableKnee=D.StableKnee; J.Profiles=table2struct(P);
        J.ProfileNote="Balanced is the existing conditional policy, not a stable global elbow. Conservative/aggressive are nearby alternatives, not independent recommendations.";
        writetable(D.Candidates,fullfile(outDir,'candidate_decision_diagnostics.csv'));
        writetable(P,fullfile(outDir,'profiles.csv'));
        if detail
            writetable(D.PairedLowpass,fullfile(outDir,'paired_lowpass.csv'));
            writetable(D.KneeSensitivity,fullfile(outDir,'knee_sensitivity.csv'));
            writetable(D.ToleranceLadder,fullfile(outDir,'tolerance_ladder.csv'));
        end
    end
    J.SourceHashes=struct('Engine',cicada_task_glm_sha256(which('cicada_task_filter_joint_stream')), ...
        'Models',cicada_task_glm_sha256(which('cicada_task_filter_models')), ...
        'TemporalTransform',cicada_task_glm_sha256(which('cicada_temporal_transform')), ...
        'Discovery',cicada_task_glm_sha256(which('cicada_task_filter_discover')), ...
        'DecisionLayer',cicada_task_glm_sha256(which('cicada_task_filter_frontier')), ...
        'Profiles',cicada_task_glm_sha256(which('cicada_task_filter_profiles')));
    J.MATLABVersion=version;
    J.Selection=struct('ExplicitlyAccepted',false,'Rationale',"",'AppliedVerified',false);
    writetable(A.Summary,fullfile(outDir,'candidate_filters.csv'));
end
f=fopen(fullfile(outDir,'assessment.json'),'w'); assert(f>=0);
cleaner=onCleanup(@()fclose(f)); fprintf(f,'%s\n',jsonencode(J,'PrettyPrint',true)); clear cleaner
if exist('D','var') && any(isfinite(D.Candidates.WorstRiskRatioVsQuadratic))
    try
        [f,V]=cicada_task_filter_frontier_decision(D,fullfile(outDir,'assessment.png'));
        close(f); writetable(V,fullfile(outDir,'overview_shortlist.csv'));
        if detail
            f=cicada_task_filter_frontier_figure(D,fullfile(outDir,'frontier.png')); close(f);
        end
    catch ME
        warning('CICADA:AdvisorFigureUnavailable','Numeric assessment saved; figure failed: %s',ME.message);
    end
end
end
