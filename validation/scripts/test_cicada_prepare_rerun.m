function test_cicada_prepare_rerun
% Synthetic directory-only test. No real acquisition is accessed.
base=tempname; mkdir(base); C=onCleanup(@()rmdir(base,'s')); %#ok<NASGU>
scan=fullfile(base,'sub-test','ses-01','foodpics_run-01'); mkdir(scan);
prefix='sub-test_ses-01_task-foodpics_run-01';
A=fullfile(scan,'cleaned',[prefix '_CICADA_auto_nonagg_bold.nii.gz']);
M=fullfile(scan,'cleaned',[prefix '_CICADA_manual_nonagg_bold.nii.gz']);
Q=fullfile(scan,'qc',[prefix '_CICADA_manual_nonagg_vs_8p_qc_vals.mat']);
D=fullfile(scan,'ic_auto_selection','IC_manual_checker.csv');
F=fullfile(scan,'ic_manual_selection','IC_manual_checker.csv');
S=fullfile(scan,'support_products','direct_data','old.tsv');
I=fullfile(scan,'support_products','ic_manual','old.tsv');
K=fullfile(scan,'melodic','melodic_mix');
U=fullfile(scan,'cleaned','user_file.txt');
H=fullfile(scan,'hrf_conditions_raw.csv');
T=fullfile(scan,'.CICADA_COMPLETE');
for p={A,M,Q,D,F,S,I,K,U,H,T}, touch(p{1}); end
cicada_prepare_rerun(scan,'manual',{D,K});
assert(isfile(A)&&isfile(D)&&isfile(F)&&isfile(S)&&isfile(K)&&isfile(U)&&isfile(H)&&isfile(T));
assert(~isfile(M)&&~isfile(Q)&&~isfile(I));
touch(M); touch(Q); touch(I);
try
    cicada_prepare_rerun(scan,'auto',{D});
    error('test:expectedError','Protected input accepted.');
catch ME
    assert(strcmp(ME.identifier,'CICADA:RerunInputConflict'),'%s',ME.message);
end
assert(isfile(A)&&isfile(D)&&isfile(T));
cicada_prepare_rerun(scan,'auto',{K});
assert(~isfile(A)&&~isfile(M)&&~isfile(Q)&&~isfile(D)&&~isfile(F)&&~isfile(S)&&~isfile(I)&&~isfile(H)&&~isfile(T));
assert(isfile(K)&&isfile(U));
assert(numel(dir(fullfile(scan,'review_history','*','draft_manual_checker.csv')))==1);
assert(numel(dir(fullfile(scan,'review_history','*','final_manual_checker.csv')))==1);
cicada_prepare_rerun(scan,'auto',{K}); % repeat after a partial attempt
assert(isfile(K)&&isfile(U));
fprintf('PASS: Auto/Manual rerun scope, input protection, archive and repeat.\n');
end
function touch(p)
d=fileparts(p); if ~isfolder(d), mkdir(d); end
fid=fopen(p,'w'); assert(fid~=-1); fprintf(fid,'sentinel'); fclose(fid);
end
