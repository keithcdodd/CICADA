function T=cicada_task_filter_group_roster(cicada_home,task_name,sub_ids,ses_ids,excludes,task_event_files)
% Prototype adapter: exactly the identifiers and pre-exclusions supplied to
% Group CICADA. No directory globbing, no automatic removal of missing scans.
sub=string(sub_ids(:)); ses=string(ses_ids(:)); ex=string(excludes(:));
task=string(task_name); n=numel(sub);
assert(n>0 && numel(ses)==n && numel(ex)==n && isscalar(task));
assert(all(ismember(ex,["0","1"])),'Expected Group exclusion flags 0/1.');
assert(all(~ismissing(sub)&~ismissing(ses)) && all(strlength(sub)>0 & strlength(ses)>0));
assert(~any(startsWith(sub,'sub-')) && ~any(startsWith(ses,'ses-')), ...
    'Use the same unprefixed string IDs as Group CICADA.');
if isempty(task_event_files), task_event_files=repmat("",n,1); end
EventsFile=string(task_event_files(:)); assert(numel(EventsFile)==n);
ScanKey="sub-"+sub+"/ses-"+ses+"/"+task;
assert(numel(unique(ScanKey))==n,'Duplicate intended acquisition.');
ScanDir=fullfile(string(cicada_home),"sub-"+sub,"ses-"+ses,task);
Selected=ex=="0";
T=table(ScanKey,ScanDir,EventsFile,Selected);
end
