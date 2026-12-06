function T = profile_cicada_group_review_io(groupDir,cicadaRoot,reviewLog)
% PROFILE_CICADA_GROUP_REVIEW_IO  Read-only wall-clock timings.
% Run on a saved Group QC snapshot. No image reads, viewer launch, review
% decisions, or writes. One measured pass (filesystem cache state unknown).
G=char(string(groupDir));
files={fullfile(G,'group_qc.mat'),fullfile(G,'group_qc_table.csv'), ...
    fullfile(G,'group_qc_provenance.json')};
operations=["MAT load";"MAT SHA256";"CSV readtable";"JSON decode";"Review queue cold";"Review queue warm UI";"Review queue verified"];
seconds=nan(7,1); megabytes=nan(7,1);
assert(isfile(files{1}),'Missing group_qc.mat');
d=dir(files{1});megabytes(1:2)=d.bytes/1e6;
t=tic;S=load(files{1},'Group_QC');seconds(1)=toc(t);
assert(isfield(S,'Group_QC') && isfield(S.Group_QC,'final_qc_table'));
fprintf('Scans: %d\n',height(S.Group_QC.final_qc_table));clear S
% Match the streaming block size used by staged review.
t=tic;h=local_sha(files{1});seconds(2)=toc(t);
fprintf('Group MAT SHA256: %s\n',h);
if isfile(files{2})
    d=dir(files{2});megabytes(3)=d.bytes/1e6;
    t=tic;C=readtable(files{2},'TextType','string');seconds(3)=toc(t);clear C
end
if isfile(files{3})
    d=dir(files{3});megabytes(4)=d.bytes/1e6;
    t=tic;J=jsondecode(fileread(files{3}));seconds(4)=toc(t);clear J
end
if nargin>=2 && ~isempty(cicadaRoot)
    cfg=struct('GroupDir',G,'CicadaRoot',cicadaRoot);
    if nargin>=3 && ~isempty(reviewLog),cfg.ReviewLogFile=reviewLog;end
    clear cicada_group_load_review_context
    t=tic;Q=cicada_group_review_queue(cfg,false);seconds(5)=toc(t);
    t=tic;Q2=cicada_group_review_queue(cfg,false);seconds(6)=toc(t);
    t=tic;Q3=cicada_group_review_queue(cfg,true);seconds(7)=toc(t);
    assert(isequaln(Q.Queue,Q2.Queue) && isequaln(Q.Queue,Q3.Queue), ...
        'Review queue changed during profiling.');clear Q Q2 Q3
end
T=table(operations,megabytes,seconds,'VariableNames', ...
    {'Operation','FileMB','WallSeconds'});
disp(T);
fprintf('Single-pass wall timings; OS/filesystem caching not controlled.\n');
end

function h=local_sha(path)
fid=fopen(path,'rb');assert(fid>=0,'Cannot read %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
d=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,1048576,'*uint8');if isempty(b),break;end
    d.update(b);
end
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));
end
