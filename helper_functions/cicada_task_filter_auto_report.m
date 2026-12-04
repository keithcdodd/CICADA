function R=cicada_task_filter_auto_report(scanKey,scanDir,eventsFile)
% Auto hook and retrospective report; no image IO; a new report each run.
ScanKey=string(scanKey); ScanDir=string(scanDir); EventsFile=string(eventsFile); Selected=true;
T=table(ScanKey,ScanDir,EventsFile,Selected);
out=fullfile(scanDir,'task_temporal_assessment',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
R=cicada_task_temporal_advisor(struct('Roster',T,'OutputDir',out,'Detail',false));
fprintf('Task temporal advisor: %s | %s (no settings applied).\n',char(R.Status),out);
end
