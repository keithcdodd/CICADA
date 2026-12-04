function O = cicada_group_methods_export_v01(cfg)
% CICADA_GROUP_METHODS_EXPORT_V01  Auto-save Group QC Methods and review image.
% No reviewer log or interactive display is required. Best-effort optional
% figure export never aborts a successful Group QC run. Does not alter QC.
% cfg.GroupDir required; ReviewLogFile optional; WriteFigure and WriteAttention default true.
assert(isstruct(cfg) && isscalar(cfg) && isfield(cfg,'GroupDir') && ...
    ~isempty(cfg.GroupDir),'GroupDir is required.');
G=char(string(cfg.GroupDir));
assert(isfolder(G) && isfile(fullfile(G,'group_qc.mat')), ...
    'Saved Group QC result is required before exporting Methods.');
writeFigure=true;
if isfield(cfg,'WriteFigure')
    assert(islogical(cfg.WriteFigure) && isscalar(cfg.WriteFigure), ...
        'WriteFigure must be a scalar logical.');
    writeFigure=cfg.WriteFigure;
end
writeAttention=true;
if isfield(cfg,'WriteAttention')
    assert(islogical(cfg.WriteAttention) && isscalar(cfg.WriteAttention), ...
        'WriteAttention must be a scalar logical.');
    writeAttention=cfg.WriteAttention;
end
O=struct('MethodsSaved',false,'FigureSaved',false, ...
    'AttentionSaved',false, ...
    'GroupDir',string(G),'Messages',strings(0,1));
try
    m=struct('GroupDir',G);
    if isfield(cfg,'ReviewLogFile') && ~isempty(cfg.ReviewLogFile)
        m.ReviewLogFile=cfg.ReviewLogFile;
    end
    R=cicada_group_review_methods_summary_v01(m);
    local_write(fullfile(G,'CICADA_methods_draft.txt'), ...
        char(R.SupplementaryMethodsDraft));
    warnings=strings(0,1);
    if isfield(R,'ManuscriptMethodsWarnings')
        warnings=string(R.ManuscriptMethodsWarnings(:));
    end
    if isempty(warnings)
        warningText='No automatic verification warnings; confirm full methods before publication.';
    else
        warningText=strjoin("- "+warnings,newline);
    end
    local_write(fullfile(G,'CICADA_methods_verification.txt'), ...
        sprintf('CICADA Methods verification items\n\n%s\n',char(warningText)));
    O.MethodsSaved=true;
catch ME
    O.Messages(end+1)="Methods generation failed: "+string(ME.message);
    warning('CICADA:MethodsExport', '%s',char(O.Messages(end)));
    try
        local_write(fullfile(G,'CICADA_methods_generation_error.txt'), ...
            char(O.Messages(end)));
    catch noteError
        warning('CICADA:MethodsErrorReceipt', ...
            'Could not write Methods error receipt: %s',noteError.message);
    end
end
% Save a descriptive scan-key table even on headless systems. These
% whisker-only candidates do NOT change CICADA outlier/exclusion status.
if writeAttention
try
    cicada_group_review_attention_v01(struct('GroupDir',G));
    O.AttentionSaved=true;
catch ME
    O.Messages(end+1)="Descriptive review CSV unavailable: "+string(ME.message);
    warning('CICADA:ReviewAttentionCSV','%s',char(O.Messages(end)));
end
end % writeAttention
if ~writeFigure,return;end
f=[];
try
    V=cicada_group_qc_dashboard(struct('GroupDir',G, ...
        'MetricSet','review','Visible','off'));
    f=V.Figure;
    set(f,'Units','pixels','Position',[100 100 1600 980]);
    drawnow;
    exportgraphics(f,fullfile(G,'CICADA_group_review_QC.png'), ...
        'Resolution',150);
    O.FigureSaved=true;
catch ME
    O.Messages(end+1)="Static QC image unavailable: "+string(ME.message);
    warning('CICADA:StaticQCImage', '%s',char(O.Messages(end)));
    try
        local_write(fullfile(G,'CICADA_static_QC_export_warning.txt'), ...
            char(O.Messages(end)));
    catch
        % Graphics errors should never prevent Group QC itself.
    end
end
if ~isempty(f) && isgraphics(f),close(f);end
end

function local_write(path,content)
% Avoid leaving an incomplete output on write failures.
tmp=[tempname(fileparts(path)),'.tmp'];
cleanup=onCleanup(@()local_cleanup(tmp)); %#ok<NASGU>
[fid,msg]=fopen(tmp,'w');
assert(fid>=0,'Cannot write Methods output: %s',msg);
n=fprintf(fid,'%s\n',content);
c=fclose(fid);
assert(n>0 && c==0,'Methods write failed: %s',path);
[ok,msg]=movefile(tmp,path,'f');
assert(ok,'Cannot publish Methods output: %s',msg);
end

function local_cleanup(path)
if isfile(path),delete(path);end
end
