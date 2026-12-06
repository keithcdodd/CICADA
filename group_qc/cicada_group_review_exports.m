function paths = cicada_group_review_exports(stageDirectory)
% CICADA_GROUP_REVIEW_EXPORTS  Discover candidate native FSLeyes label files.
% Only inspect the unique stage directory, not the workspace or derivatives.
% Any filename/extension is allowed (including Untitled). The staged-review
% parser must validate the selected file before it can be used. Unexpected
% files are not silently skipped merely because they fail to parse.
folder=char(string(stageDirectory));
assert(isfolder(folder),'Staged review directory missing.');
reserved=["CICADA_STAGED_IC_checker.csv", "CICADA_AUTO_REFERENCE.csv", ...
    "stage_manifest.json", "README_review_instructions.txt", ...
    "CICADA_APPROVAL_PROPOSAL.csv"];
D=dir(folder);
paths=strings(0,1);
for k=1:numel(D)
    name=string(D(k).name);
    if D(k).isdir || startsWith(name,".") || startsWith(name,"~$") || ...
            any(strcmpi(name,reserved))
        continue
    end
    path=fullfile(folder,char(name));
    % Reject links/redirected files rather than importing outside the stage.
    canonical=char(java.io.File(path).getCanonicalPath());
    expected=fullfile(char(java.io.File(folder).getCanonicalPath()),char(name));
    assert(strcmp(canonical,expected) && isfile(path), ...
        'Export candidate is not a regular file in the staged directory: %s',path);
    paths(end+1,1)=string(path); %#ok<AGROW>
end
paths=sort(paths);
end
