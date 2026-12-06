%% Manual CICADA: independent per-scan review (optional)
% For selective review following Group QC, prefer example_Group_CICADA_Review.m.
% For independent manual review, inspect the MELODIC maps/time courses and
% IC_auto_checker.csv. Save a separate IC_manual_checker.csv with the same
% structure (SignalLabel: 1 signal, 0 noise); never overwrite Auto labels.
% Run only for scans whose Manual classifications you have verified.

CICADA_script_path = '/path/to/CICADA';
addpath(genpath(CICADA_script_path))
base_dir = '/path/to/project';

mel_fol = [];

cicada_dir = [base_dir, '/bids_data/derivatives/cicada'];
sub_ids = {'001', '002', '003'};
ses_id = '01'; % which scan has the functional scan
task_name = 'rest'; % e.g. 'nback_run-01'

% QC comparison: 8p = 6 motion parameters + CSF + white matter.
% Other supported options include 6p, 12p, 16p, 18p, 24p, 28p, 30p,
% 32p and 36p. Or give a comparison image path for each subject.
compare_files = {'8p'};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% usually do not need to edit below here

if isempty(compare_files)
    compare_files = {'8p'}; % if just doing default or forgot to set the parameter
end

if length(compare_files) ~= length(sub_ids)
    if length(compare_files) ~= 1
        % assuming you are running one session and one task at a time here
        fprintf('Compare Files must either be the same length as the subjects you are looking at, or length of 1\n')
        return;
    end
end


% loop through the subjects
for i = 1:length(sub_ids)
    % grab current sub id
    sub_id = sub_ids{i};
    output_dir = [cicada_dir, '/sub-', sub_id, '/ses-', ses_id, '/', task_name];

    % default melodic folder location
    mel_fol = [cicada_dir, '/sub-', sub_id, '/ses-', ses_id, '/', task_name, '/melodic'];
    
    % comparison(s)
    if length(compare_files) > 1
        compare_file = compare_files{i};
    elseif isempty(compare_files)
        compare_file = '8p'; % defaults to 8p comparison
    else
        compare_file = compare_files{1};
    end

    IC_manual_checker = [output_dir, '/ic_auto_selection/IC_manual_checker.csv'];

    fmriprep_manual_CICADA(cicada_dir, sub_id, ses_id, task_name, IC_manual_checker, compare_file, mel_fol)
end

