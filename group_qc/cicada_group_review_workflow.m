function O = cicada_group_review_workflow(cfg)
% CICADA_GROUP_REVIEW_WORKFLOW  Optional entrypoint for iterative Group IC QC.
%
% Built on existing CICADA Group outputs, reviewer decisions, Manual CICADA,
% and the validated QC-only incremental refresh. No new denoising algorithm.
%
% Minimal configuration (same for all actions):
%   cfg = struct('GroupDir', '/path/to/current/group/qc', ...
%       'CicadaRoot','/path/to/current/cicada/derivatives', ...
%       'ReviewLogFile','/path/to/review_log.tsv');
%
% Actions:
%   status           (default): show outliers and pending human/Manual work
%   review_next              : stage first pending outlier, no canonical checker
%   review                   : stage cfg.ScanKey with explicit ReviewLogFile
%   stage_preview            : preview staged CSV or FSLeyes export (read-only)
%   stage_commit             : explicitly approve staged labels/unchanged Auto
%   defer_preview            : preview a flagged scan's unresolved disposition
%   defer                    : record a guarded, reasoned unresolved event
%   reconsider_preview       : preview explicit reopening of a prior deferral
%   reconsider               : reopen prior deferred review to pending
%   finalize_preview         : preview cfg.ScanKeys review sign-off
%   finalize                 : record explicit sign-off, ConfirmManualChanges
%   manual_preflight         : check a pending changed scan; no processing
%   manual_run               : process cfg.ScanKey, ConfirmRun=true
%   manual_verify_existing   : recover prior run, ConfirmVerifyExisting=true
%   manual_batch_preflight   : verify all pending Manual decisions, no writes
%   manual_batch_run         : sequential execution, ConfirmRun=true; resumable
%                              via recorded statuses; stops on first failure
%   refresh_preview          : detect changed scan sources; no processing
%   refresh                  : incremental QC, ConfirmRefresh=true
%   qc_dashboard             : optional scalar-QC visualization; no processing
%   methods_preview          : read-only saved-QC Methods and supplementary boilerplate
%
% For finalize: cfg.ReviewerID and cfg.ScanKeys required; cfg.ReviewNotes
% OPTIONAL. Exact IC label changes are recorded without handwritten notes.
%
% A refresh reuses unchanged per-scan QC checkpoints, recomputes only
% changed acquisitions, reclassifies the complete frozen cohort, and
% writes a NEW QC-only result. It does not rebuild full Group imaging,
% masks, or Group ICA. The next iteration should use the returned OutputDir.
%
% Review staging writes only a separate workspace. Only stage_commit,
% defer, reconsider, finalize, manual_run, manual_verify_existing, and refresh can write
% canonical reviewer/source data; never on merely opening FSLeyes.
% This remains a development interface pending broader QA and release.

assert(nargin == 1 && isstruct(cfg) && isscalar(cfg), ...
    'Provide one scalar configuration struct.');
assert(isfield(cfg,'GroupDir') && isfield(cfg,'CicadaRoot'), ...
    'GroupDir and CicadaRoot are required.');
action='status';
if isfield(cfg,'Action') && ~isempty(cfg.Action)
    action=lower(strtrim(char(string(cfg.Action))));
end
names={'status','review_next','review','stage_preview','stage_commit', ...
    'defer_preview','defer','reconsider_preview','reconsider', ...
    'finalize_preview','finalize', ...
    'manual_preflight','manual_run','manual_verify_existing', ...
    'manual_batch_preflight','manual_batch_run', ...
    'refresh_preview','refresh','qc_dashboard','methods_preview'};
assert(ismember(action,names),'Unknown Group review action: %s',action);

queueCfg=struct('GroupDir',cfg.GroupDir,'CicadaRoot',cfg.CicadaRoot);
if isfield(cfg,'ReviewLogFile') && ~isempty(cfg.ReviewLogFile)
    queueCfg.ReviewLogFile=cfg.ReviewLogFile;
end
assert(~isfield(cfg,'CompletedStatuses') || isempty(cfg.CompletedStatuses), ...
    'CompletedStatuses overrides are unsafe for recorded human reviews.');

O=struct('Action',string(action),'GroupDir',string(cfg.GroupDir), ...
    'Result',[],'NoChanges',false);
switch action
    case 'status'
        O.Result=cicada_group_review_queue(queueCfg);
        fprintf('  Manual execution pending: %d\n', ...
            O.Result.Summary.ManualExecutionPending);
        fprintf('  Deferred/unresolved human reviews: %d\n', ...
            O.Result.Summary.UnresolvedReviewsAllScans);
        fprintf('  New human reviews needed: %d\n',height(O.Result.Pending));
        if height(O.Result.Pending)>0
            disp(O.Result.Pending(:,{'scan_key','outlier_reasons', ...
                'review_status'}));
        end

    case {'review_next','review'}
        if strcmp(action,'review_next')
            status=cicada_group_review_queue(queueCfg);
            if isempty(status.Pending)
                fprintf(['No currently flagged, unreviewed scans ready to stage. ', ...
                    'Check Manual-pending and deferred/unresolved counts.\n']);
                O.Result=status;
                return
            end
            key=status.Pending.scan_key(1);
        else
            assert(isfield(cfg,'ScanKey') && ~isempty(cfg.ScanKey), ...
                'Specify cfg.ScanKey for the review action.');
            key=string(cfg.ScanKey);
        end
        local_need_log(cfg);
        s=struct('Action','start','GroupDir',cfg.GroupDir, ...
            'CicadaRoot',cfg.CicadaRoot,'ReviewLogFile',cfg.ReviewLogFile, ...
            'ScanKey',key,'ReviewWorkspaceRoot', ...
            local_workspace(cfg));
        if isfield(cfg,'LaunchViewer'),s.LaunchViewer=cfg.LaunchViewer;end
        if isfield(cfg,'OpenInspectionReport')
            s.OpenInspectionReport=cfg.OpenInspectionReport;
        end
        if isfield(cfg,'OpenStagedCSV')
            s.OpenStagedCSV=cfg.OpenStagedCSV;
        end
        if isfield(cfg,'AllowDiscretionaryReview')
            s.AllowDiscretionaryReview=cfg.AllowDiscretionaryReview;
        end
        if isfield(cfg,'DiscretionaryReason')
            s.DiscretionaryReason=cfg.DiscretionaryReason;
        end
        if strcmp(action,'review') && isfield(cfg,'AllowReReview')
            s.AllowReReview=cfg.AllowReReview;
            if isfield(cfg,'ReReviewReason'),s.ReReviewReason=cfg.ReReviewReason;end
        end
        O.Result=cicada_group_review_stage(s);

    case {'stage_preview','stage_commit'}
        local_need_log(cfg);
        assert(isfield(cfg,'ScanKey') && ~isempty(cfg.ScanKey) && ...
            isfield(cfg,'StageDirectory') && ~isempty(cfg.StageDirectory), ...
            'Specify ScanKey and StageDirectory for staging actions.');
        s=cfg;
        if strcmp(action,'stage_preview')
            s.Action='preview';
        else
            s.Action='commit';
            assert(isfield(cfg,'ConfirmCommit') && ...
                isequal(cfg.ConfirmCommit,true), ...
                'Set ConfirmCommit=true after reviewing stage_preview.');
        end
        O.Result=cicada_group_review_stage(s);

    case {'defer_preview','defer','reconsider_preview','reconsider'}
        local_need_log(cfg);
        assert(isfield(cfg,'ScanKey') && ~isempty(cfg.ScanKey), ...
            'Specify exactly one ScanKey for a review disposition.');
        d=cfg;
        O.Result=cicada_group_review_disposition_v01(d);

    case {'finalize_preview','finalize'}
        local_need_log(cfg);
        reviewCfg=queueCfg;
        reviewCfg.ReviewLogFile=cfg.ReviewLogFile;
        if isfield(cfg,'ScanKeys') && ~isempty(cfg.ScanKeys)
            reviewCfg.ScanKeys=cfg.ScanKeys;
        elseif isfield(cfg,'ScanKey') && ~isempty(cfg.ScanKey)
            reviewCfg.ScanKeys=cfg.ScanKey;
        else
            error('Specify cfg.ScanKeys or cfg.ScanKey to finalize review.');
        end
        assert(isfield(cfg,'ReviewerID') && ~isempty(cfg.ReviewerID), ...
            'ReviewerID required for completed human review.');
        reviewCfg.ReviewerID=cfg.ReviewerID;
        if isfield(cfg,'ReviewNotes')
            reviewCfg.ReviewNotes=cfg.ReviewNotes;
        end
        if isfield(cfg,'ConfirmManualChanges')
            reviewCfg.ConfirmManualChanges=cfg.ConfirmManualChanges;
        end
        reviewCfg.Action='preview';
        if strcmp(action,'finalize')
            assert(isfield(cfg,'ConfirmFinalize') && ...
                isequal(cfg.ConfirmFinalize,true), ...
                'Set ConfirmFinalize=true after reviewing the sign-off preview.');
            reviewCfg.Action='commit';
        end
        O.Result=cicada_group_review_finalize(reviewCfg);

    case {'manual_preflight','manual_run','manual_verify_existing'}
        local_need_log(cfg);
        assert(isfield(cfg,'ScanKey') && ~isempty(cfg.ScanKey), ...
            'Specify cfg.ScanKey for Manual processing.');
        m=queueCfg;
        m.ReviewLogFile=cfg.ReviewLogFile;
        m.ScanKey=cfg.ScanKey;
        if isfield(cfg,'CompareTag') && ~isempty(cfg.CompareTag)
            m.CompareTag=cfg.CompareTag;
        end
        m.Action='preflight';
        if strcmp(action,'manual_run')
            m.Action='run';
            assert(isfield(cfg,'ConfirmRun') && isequal(cfg.ConfirmRun,true), ...
                'Set ConfirmRun=true for actual Manual CICADA processing.');
            m.ConfirmRun=true;
        elseif strcmp(action,'manual_verify_existing')
            m.Action='verify_existing';
            assert(isfield(cfg,'ConfirmVerifyExisting') && ...
                isequal(cfg.ConfirmVerifyExisting,true), ...
                'Set ConfirmVerifyExisting=true for existing-output recovery.');
            m.ConfirmVerifyExisting=true;
        end
        O.Result=cicada_group_manual_execute(m);

    case {'manual_batch_preflight','manual_batch_run'}
        local_need_log(cfg);
        O.Result=cicada_group_manual_batch(cfg);

    case 'methods_preview'
        % Report only what the SAVED Group QC and reviewer log establish.
        % This does not attest audit receipts or materialized images.
        local_need_log(cfg);
        O.Result=cicada_group_review_methods_summary_v01(struct( ...
            'GroupDir',cfg.GroupDir,'ReviewLogFile',cfg.ReviewLogFile));
        fprintf(['PRELIMINARY CICADA METHODS DRAFT - NOT VERIFIED FOR ', ...
            'PUBLICATION. Review ManuscriptMethodsWarnings and ', ...
            'MethodsReportingChecklist.\n\n']);
        fprintf('%s\n',char(O.Result.SupplementaryMethodsDraft));
        fprintf('\nUNVERIFIED REPORTING ITEMS:\n');
        for w=O.Result.ManuscriptMethodsWarnings(:)'
            fprintf(' - %s\n',char(w));
        end

    case 'qc_dashboard'
        % Read-only visual QC; explicit button is required to open IC review.
        d=struct('GroupDir',cfg.GroupDir,'CicadaRoot',cfg.CicadaRoot);
        for field={'MetricSet','Metrics','Visible', ...
                'ReviewLogFile','ReviewWorkspaceRoot', ...
                'OpenInspectionReport','OpenInspectionReferenceCSV','OpenStagedCSV', ...
                'AllowDiscretionaryReview','LaunchReviewViewer','ReviewerID','AutoAdvanceReview'}
            name=field{1};
            if isfield(cfg,name)
                d.(name)=cfg.(name);
            end
        end
        O.Result=cicada_group_qc_dashboard(d);

    case {'refresh_preview','refresh'}
        local_need_log(cfg);
        c=cfg;
        c.PreviousGroupDir=cfg.GroupDir;
        c.Action='preview';
        preview=cicada_group_qc_refresh(c);
        O.Preview=preview;
        O.Result=preview;
        if strcmp(action,'refresh_preview')
            return
        end
        if preview.ChangedCount==0
            O.NoChanges=true;
            fprintf('No changed acquisitions: current Group QC is still valid.\n');
            return
        end
        assert(isfield(cfg,'ConfirmRefresh') && ...
            isequal(cfg.ConfirmRefresh,true), ...
            'Set ConfirmRefresh=true after examining the change preview.');
        c.Action='run';
        c.ConfirmRun=true;
        O.Result=cicada_group_qc_refresh(c);
        assert(O.Result.Completed, ...
            'Group QC refresh has not completed successfully.');
        fprintf('Next iteration GroupDir: %s\n',char(O.Result.OutputDir));
end
end

function path=local_workspace(cfg)
path=fullfile(getenv('HOME'),'Downloads','CICADA_review_staging');
if isfield(cfg,'ReviewWorkspaceRoot') && ~isempty(cfg.ReviewWorkspaceRoot)
    path=char(string(cfg.ReviewWorkspaceRoot));
end
end

function local_need_log(cfg)
assert(isfield(cfg,'ReviewLogFile') && ...
    ~isempty(cfg.ReviewLogFile) && isfile(char(string(cfg.ReviewLogFile))), ...
    'An existing ReviewLogFile is required for this action.');
end
