%% ========================================================================
% BNST-DBS EEG/LFP ANALYSIS PIPELINE ¡ª PUBLIC VERSION
% Corresponds to:
% "When Avoiding Loss Matters: BNST-Centred Circuit Dynamics Linking
%  Behaviour to Deep Brain Stimulation Outcomes in Treatment-Resistant
%  Depression"
%
% MATLAB R2019b + EEGLAB
% External project functions required:
%   1) sub_stft.m
%   2) simple_mixed_anova.m
%
% IMPORTANT ¡ª ICA
% ICA decomposition and artifact-component rejection were performed
% manually for each participant during the original preprocessing.
% Therefore, this script starts from continuous datasets that have already
% been ICA-cleaned and does not repeat ICA or IC rejection.
% ========================================================================
%% ========================================================================
% 0. PATHS
% ========================================================================
ROOT = 'E:\MDD_LFP_data\LFP_Data\';
RAW_EEG_DIR = fullfile(ROOT, '1_Preprocessing', 'RawData');
FILTERED_EEG_DIR = fullfile(ROOT, '1_Preprocessing', 'FilteredData');
LFP_BIPOLAR_IN_DIR = fullfile(ROOT, '3_Preprocessing_LFPelectrodes', 'BNST', 'eeglab_study', '3_rm_ch_rm_scalpeeg');
LFP_BIPOLAR_OUT_DIR = fullfile(ROOT, '3_Preprocessing_LFPelectrodes', 'BNST', 'eeglab_study', '4_bipolar_rereferencing');
LFP_FILTERED_DIR = fullfile(ROOT, '3_Preprocessing_LFPelectrodes', 'BNST', 'eeglab_study', '5_filtered');
% Public automated scalp analysis starts here:
ICA_CLEAN_CONTINUOUS_DIR = fullfile(ROOT, 'Scalp_EEG', '6_ICA_cleaned_continuous');
SCALP_CUE_EPOCH_DIR = fullfile(ROOT, 'Scalp_EEG', '6_ICA', '6_1_ICA_cue');
SCALP_FB_EPOCH_DIR = fullfile(ROOT, 'Scalp_EEG', '6_ICA', '6_2_ICA_feedback');
SCALP_CUE_CLEAN_DIR = fullfile(ROOT, 'Scalp_EEG', '7_reject_200uV_cue');
SCALP_FB_CLEAN_DIR = fullfile(ROOT, 'Scalp_EEG', '7_reject_200uV_feedback');
BNST_CUE_DIR = fullfile(ROOT, 'BNST', '7_reject_200uV_cue');
BNST_FB_DIR = fullfile(ROOT, 'BNST', '7_reject_200uV_feedback');
HYP_CUE_DIR = fullfile(ROOT, 'Hypothalamus', '7_reject_200uV_cue');
HYP_FB_DIR = fullfile(ROOT, 'Hypothalamus', '7_reject_200uV_feedback');
CONNECTIVITY_DIR = fullfile(ROOT, 'Processed3channel');
BEHA_DIR = fullfile(ROOT, 'Trial_by_trial_analysis', 'Beha');
TRIAL_CNV_DIR = fullfile(ROOT, 'Trial_by_trial_analysis','ERP_Cue', 'BNST_CNV_outputs_trialwise');
TRIAL_LPP_DIR = fullfile(ROOT, 'Trial_by_trial_analysis','ERP_Feedback', 'BNST_LPP_outputs_trialwise');
%% ========================================================================
% 1. REFERENCE PREPROCESSING PARAMETERS
%    Scalp: 0.1-30 Hz, 48-52 Hz notch, 500 Hz
%    LFP:   0.1-90 Hz, 48-52 Hz notch, 500 Hz
%
% These blocks document the preprocessing parameters used before the
% participant-specific manual ICA-cleaning step.
% ========================================================================
if exist(RAW_EEG_DIR, 'dir')
    if ~exist(FILTERED_EEG_DIR, 'dir')
        mkdir(FILTERED_EEG_DIR);
    end
    files = dir(fullfile(RAW_EEG_DIR, '*.vhdr'));
    for i = 1:numel(files)
        EEG = pop_loadbv(RAW_EEG_DIR,files(i).name,[], []);
        EEG = eeg_checkset(EEG);
        EEG = pop_eegfiltnew(EEG,'locutoff', 0.1);
        EEG = pop_eegfiltnew(EEG,'hicutoff', 30);
        EEG = pop_eegfiltnew(EEG, 'locutoff', 48, 'hicutoff', 52, 'revfilt', 1);
        EEG = pop_resample(EEG, 500);
        eeg_out_name = [erase(files(i).name, '.vhdr') '.set'];
        pop_saveset(EEG, 'filename', eeg_out_name, 'filepath', FILTERED_EEG_DIR);
    end
end
%% ========================================================================
% 2. DBS-LFP BIPOLAR REREFERENCING AND FILTERING
% ========================================================================
if exist(LFP_BIPOLAR_IN_DIR, 'dir')
    if ~exist(LFP_BIPOLAR_OUT_DIR, 'dir')
        mkdir(LFP_BIPOLAR_OUT_DIR);
    end
    files = dir(fullfile(LFP_BIPOLAR_IN_DIR, '*.set'));
    for i = 1:numel(files)
        EEG = pop_loadset('filename', files(i).name, 'filepath', LFP_BIPOLAR_IN_DIR);
        raw = EEG.data;
        % Expected order:
        % L0 L1 L2 L3 L4 L5 L6 L7
        % R0 R1 R2 R3 R4 R5 R6 R7
        if size(raw, 1) < 16
            warning('%s has fewer than 16 monopolar contacts; skipped.', files(i).name);
            continue;
        end
        % Left:
        % L7-L6, L6-L5, ..., L1-L0
        EEG.data(1:7, :) = raw(8:-1:2, :) - raw(7:-1:1, :);
        % Right:
        % R7-R6, R6-R5, ..., R1-R0
        EEG.data(8:14, :) = raw(16:-1:10, :) - raw(15:-1:9, :);
        EEG.data = EEG.data(1:14, :);
        EEG.nbchan = 14;
        bipLabels = {'L7-L6', 'L6-L5', 'L5-L4', 'L4-L3', 'L3-L2', 'L2-L1', 'L1-L0', 'R7-R6', 'R6-R5', 'R5-R4', 'R4-R3', 'R3-R2', 'R2-R1', 'R1-R0'};
        for ch = 1:14
            EEG.chanlocs(ch).labels = bipLabels{ch};
        end
        EEG.chanlocs = EEG.chanlocs(1:14);
        outName = [erase(files(i).name, '.set') '_bip.set'];
        pop_saveset(EEG, 'filename', outName, 'filepath', LFP_BIPOLAR_OUT_DIR);
    end
end
if exist(LFP_BIPOLAR_OUT_DIR, 'dir')
    if ~exist(LFP_FILTERED_DIR, 'dir')
        mkdir(LFP_FILTERED_DIR);
    end
    files = dir(fullfile(LFP_BIPOLAR_OUT_DIR, '*.set'));
    for i = 1:numel(files)
        EEG = pop_loadset('filename', files(i).name, 'filepath', LFP_BIPOLAR_OUT_DIR);
        EEG = pop_eegfiltnew(EEG, 'locutoff', 0.1);
        EEG = pop_eegfiltnew(EEG, 'hicutoff', 90);
        EEG = pop_eegfiltnew(EEG, 'locutoff', 48, 'hicutoff', 52, 'revfilt', 1);
        EEG = pop_resample(EEG, 500);
        pop_saveset(EEG, 'filename', files(i).name, 'filepath', LFP_FILTERED_DIR);
    end
end
%% ========================================================================
% 3. SCALP EPOCHING FROM MANUALLY ICA-CLEANED CONTINUOUS DATA
%
% ICA component selection/removal is intentionally NOT automated here.
%
% During the original preprocessing, ICA decomposition and the identification
% and removal of ocular/muscle components were performed interactively for
% each participant.
%
% Public automated analysis starts from:
% ICA_CLEAN_CONTINUOUS_DIR
% ========================================================================
if exist(ICA_CLEAN_CONTINUOUS_DIR, 'dir')
    if ~exist(SCALP_CUE_EPOCH_DIR, 'dir')
        mkdir(SCALP_CUE_EPOCH_DIR);
    end
    if ~exist(SCALP_FB_EPOCH_DIR, 'dir')
        mkdir(SCALP_FB_EPOCH_DIR);
    end
    files = dir(fullfile(ICA_CLEAN_CONTINUOUS_DIR, '*.set'));
    for i = 1:numel(files)
        EEG = pop_loadset('filename', files(i).name, 'filepath', ICA_CLEAN_CONTINUOUS_DIR);
        % --------------------------------------------------------------
        % Cue-locked epochs:
        % -1000 to 1000 ms
        % --------------------------------------------------------------
        EEG_cue = pop_epoch(EEG, {'S 1','S 2','S 3','S 4'}, [-1 1], 'epochinfo', 'yes');
        pop_saveset(EEG_cue, 'filename', files(i).name, 'filepath', SCALP_CUE_EPOCH_DIR);
        % --------------------------------------------------------------
        % Feedback-locked epochs:
        % -1600 to 2000 ms
        % --------------------------------------------------------------
        EEG_fb = pop_epoch(EEG, {'S 31','S 32'}, [-1.6 2], 'epochinfo', 'yes');
        pop_saveset(EEG_fb, 'filename', files(i).name, 'filepath', SCALP_FB_EPOCH_DIR);
    end
end
%% ========================================================================
% 4. SCALP ¡À200 uV EPOCH REJECTION AND ERP BASELINE
% ========================================================================
reject_scalp_epochs(SCALP_CUE_EPOCH_DIR, SCALP_CUE_CLEAN_DIR, [-1 1]);
reject_scalp_epochs(SCALP_FB_EPOCH_DIR, SCALP_FB_CLEAN_DIR, [-1.6 2]);
%% ========================================================================
% 5A. CUE-LOCKED CNV: SCALP
%
% Electrodes:
% F3, Fz, F4
%
% ERP baseline:
% -200 to 0 ms
%
% CNV:
% 600-800 ms
% ========================================================================
if exist(SCALP_CUE_CLEAN_DIR, 'dir')
    [CNV_scalp, ERP_scalp_cue, cue_times, cue_trial_counts ] = cue_erp_analysis(SCALP_CUE_CLEAN_DIR, {'F3','Fz','F4'});
    simple_mixed_anova(CNV_scalp, [], {'Condition'});
end
%% ========================================================================
% 5B. FEEDBACK-LOCKED LPP: SCALP
%
% Electrodes:
% F3, Fz, F4
%
% ERP baseline:
% -200 to 0 ms
%
% LPP:
% 700-900 ms
%
% IMPORTANT FIX:
%
% The feedback time vector is now stored explicitly while EEG is still
% available. The previous implementation cleared EEG before attempting:
%
%     times = EEG.times(times)
%
% which would cause MATLAB to fail.
% ========================================================================
if exist(SCALP_FB_CLEAN_DIR, 'dir')
    [LPP_scalp, ERP_scalp_fb, feedback_times_scalp ] = feedback_erp_analysis(SCALP_FB_CLEAN_DIR, {'F3','Fz','F4'});
    simple_mixed_anova(LPP_scalp, [], {'Condition'});
end
%% ========================================================================
% 5C. CUE-LOCKED CNV: BNST
%
% All retained target-localized bipolar contacts.
% CNV = 600-800 ms.
% ========================================================================
if exist(BNST_CUE_DIR, 'dir')
    [CNV_BNST, ERP_BNST_cue, cue_times_BNST, cue_trial_counts_BNST ] = cue_erp_analysis(BNST_CUE_DIR, {});
    simple_mixed_anova(CNV_BNST, [], {'Condition'});
end
%% ========================================================================
% 5C. CUE-LOCKED CNV: HYPOTHALAMUS
% ========================================================================
if exist(HYP_CUE_DIR, 'dir')
    [CNV_HYP, ERP_HYP_cue, cue_times_HYP, cue_trial_counts_HYP ] = cue_erp_analysis(HYP_CUE_DIR, {});
    simple_mixed_anova(CNV_HYP, [], {'Condition'});
end
%% ========================================================================
% 5D. FEEDBACK-LOCKED LPP: BNST
%
% All retained target-localized bipolar contacts.
% LPP = 700-900 ms.
% ========================================================================
if exist(BNST_FB_DIR, 'dir')
    [LPP_BNST, ERP_BNST_fb, feedback_times_BNST ] = feedback_erp_analysis(BNST_FB_DIR, {});
    simple_mixed_anova(LPP_BNST, [], {'Condition'});
end
%% ========================================================================
% 5D. FEEDBACK-LOCKED LPP: HYPOTHALAMUS
% ========================================================================
if exist(HYP_FB_DIR, 'dir')
    [LPP_HYP, ERP_HYP_fb, feedback_times_HYP ] = feedback_erp_analysis(HYP_FB_DIR, {});
    simple_mixed_anova(LPP_HYP, [], {'Condition'});
end
%% ========================================================================
% 6A. PREPARE CONNECTIVITY INPUTS
%
% Connectivity inputs are generated explicitly here.
%
% ch1:
% arithmetic mean of seven frontal scalp EEG electrodes:
%
% Fp1, Fp2, F3, F4, F7, F8, Fz
%
% ch2:
% arithmetic mean of all bipolar BNST contact pairs that have already been
% retained on the basis of target localization.
%
% Scalp EEG and BNST trials are matched using the shared EEGLAB urevent
% identifier associated with the event at 0 ms.
%
% Only trials available in BOTH modalities are retained.
%
% Subject ¡Á condition cells containing fewer than three matched artefact-free
% trials are excluded from the connectivity analysis.
%
% The original folder name "Processed3channel" is retained only for
% compatibility with the original project directory structure.
%
% The datasets generated below contain:
%
%   channel 1 = FrontalMean7
%   channel 2 = BNSTMean
% ========================================================================
FRONTAL_LABELS = {'Fp1', 'Fp2', 'F3', 'F4', 'F7', 'F8', 'Fz'};
MIN_CONNECTIVITY_TRIALS = 3;
if ~exist(CONNECTIVITY_DIR, 'dir')
    mkdir(CONNECTIVITY_DIR);
end
%% ------------------------------------------------------------------------
% Cue connectivity input
% -------------------------------------------------------------------------
prepare_connectivity_inputs(SCALP_CUE_CLEAN_DIR, BNST_CUE_DIR, CONNECTIVITY_DIR, 'cue', {'Go_to_win', 'Nogo_to_win', 'Go_to_avoid_loss', 'Nogo_to_avoid_loss'}, FRONTAL_LABELS, MIN_CONNECTIVITY_TRIALS);
%% ------------------------------------------------------------------------
% Feedback connectivity input
% -------------------------------------------------------------------------
prepare_connectivity_inputs(SCALP_FB_CLEAN_DIR, BNST_FB_DIR, CONNECTIVITY_DIR, 'feedback', {'Reward', 'Avoid_loss', 'Loss'}, FRONTAL_LABELS, MIN_CONNECTIVITY_TRIALS);
%% ========================================================================
% 6B. THETA-BAND wPLI
%
% STFT:
% 400-ms Hanning window
%
% Frequency range:
% 1-90 Hz
%
% Primary connectivity band:
% theta = 4-8 Hz
%
% Cross-spectrum:
%
%       Sxy = Sfrontal .* conj(SBNST)
%
% Weighted phase-lag index:
%
%       | mean(Im(Sxy)) |
% wPLI = -----------------
%        mean(|Im(Sxy)|)
%
% The mean is taken across trials within subject and condition.
%
% Baseline:
% -800 to -200 ms
%
% Cue windows:
% 0-500 ms
% 500-1000 ms
%
% Feedback windows:
% 0-500 ms
% 500-1000 ms
% 1000-1500 ms
% 1500-2000 ms
%
% IMPORTANT FIX:
%
% Every condition is independently stored as:
%
%       subjects ¡Á 1 ¡Á time windows
%
% Consequently, column 1 always represents the condition named by the file.
% ========================================================================
F_ROI = 1:1:90;
WIN_SEC = 0.4;
THETA_BAND = [4 8];
%% ------------------------------------------------------------------------
% Cue
% -------------------------------------------------------------------------
CUE_CONDITIONS = {'Go_to_win', 'Nogo_to_win', 'Go_to_avoid_loss', 'Nogo_to_avoid_loss'};
CUE_WINDOWS = {[0 500], [500 1000]};
CUE_WINDOW_NAMES = {'0_500ms', '500_1000ms'};
compute_wpli_set(CONNECTIVITY_DIR, CUE_CONDITIONS, CUE_WINDOWS, CUE_WINDOW_NAMES, F_ROI, WIN_SEC, THETA_BAND, MIN_CONNECTIVITY_TRIALS);
%% ------------------------------------------------------------------------
% Feedback
% -------------------------------------------------------------------------
FB_CONDITIONS = {'Reward', 'Avoid_loss', 'Loss'};
FB_WINDOWS = {[0 500], [500 1000], [1000 1500], [1500 2000]};
FB_WINDOW_NAMES = {'0_500ms', '500_1000ms', '1000_1500ms', '1500_2000ms'};
compute_wpli_set(CONNECTIVITY_DIR, FB_CONDITIONS, FB_WINDOWS, FB_WINDOW_NAMES, F_ROI, WIN_SEC, THETA_BAND, MIN_CONNECTIVITY_TRIALS);
%% ========================================================================
% 6C. PRIMARY wPLI STATISTICS
%
% Primary window:
% 500-1000 ms
%
% Subjects are aligned across condition-specific result files by filename.
% Only subjects with finite values in every condition enter the corresponding
% repeated-measures ANOVA.
% ========================================================================
%% ------------------------------------------------------------------------
% Cue:
% four conditions
% -------------------------------------------------------------------------
cue_data = load_wpli_complete_cases(CONNECTIVITY_DIR, CUE_CONDITIONS, 2);
fprintf('Cue wPLI complete-case N = %d\n', size(cue_data, 1));
if ~isempty(cue_data)
    simple_mixed_anova(cue_data, [], {'Condition'});
end
%% ------------------------------------------------------------------------
% Feedback:
% three conditions
% -------------------------------------------------------------------------
feedback_data = load_wpli_complete_cases(CONNECTIVITY_DIR, FB_CONDITIONS, 2);
fprintf('Feedback wPLI complete-case N = %d\n', size(feedback_data, 1));
if ~isempty(feedback_data)
    simple_mixed_anova(feedback_data, [], {'Condition'});
end
%% ========================================================================
% 7A. TRIAL-BY-TRIAL GLME
%
% CUE:
% BNST CNV at trial n -> accuracy at trial n+1
%
% Model:
%
% Acc_n+1 ~ 1 + zERP_n + (1|subj)
%
% Distribution:
% Binomial
%
% Link:
% logit
%
% ERP values are z-scored within subject ¡Á condition.
%
% |zERP| > 3 trials are removed.
%
% Subject ¡Á condition cells with fewer than five usable trials or zero
% variance are excluded before standardization/model fitting.
% ========================================================================
CUE_GLME_CONDITIONS = {'Go_to_win', 'Nogo_to_win', 'Nogo_to_avoid_loss', 'Go_to_avoid_loss'};
[cue_trial_table, cue_glme_results ] = run_trial_glme(BEHA_DIR, TRIAL_CNV_DIR, 'BNST_Subj_*_trialwise.mat', 'CNV160', 'Cond160', CUE_GLME_CONDITIONS, 'zERP', 'BNST_CNV');
cue_outfile = fullfile(pwd, 'TrialByTrial_CNV_Results.xlsx');
writetable(cue_trial_table, cue_outfile, 'Sheet', 'TrialLevel');
writetable(cue_glme_results, cue_outfile, 'Sheet', 'LME_Results_Cue');
fprintf('Cue GLME results saved to: %s\n', cue_outfile);
%% ========================================================================
% 7B. TRIAL-BY-TRIAL GLME
%
% FEEDBACK:
% BNST LPP at trial n -> accuracy at trial n+1
%
% Model:
%
% Acc_n+1 ~ 1 + zLPP_n + (1|subj)
% ========================================================================
FB_GLME_CONDITIONS = {'Reward', 'AvoidLoss', 'Loss'};
[fb_trial_table, fb_glme_results ] = run_trial_glme(BEHA_DIR, TRIAL_LPP_DIR, 'BNST_Subj_*_trialwise.mat', 'LPP160', 'Cond160', FB_GLME_CONDITIONS, 'zLPP', 'BNST_LPP');
fb_outfile = fullfile(pwd, 'TrialByTrial_LPP_Results.xlsx');
writetable(fb_trial_table, fb_outfile, 'Sheet', 'TrialLevel_Feedback');
writetable(fb_glme_results, fb_outfile, 'Sheet', 'LME_Results_Feedback');
fprintf('Feedback GLME results saved to: %s\n', fb_outfile);
fprintf('\n=== BNST-DBS public analysis pipeline completed. ===\n');
%% ========================================================================
% LOCAL FUNCTION:
% SCALP ARTIFACT REJECTION
% ========================================================================
function reject_scalp_epochs(in_dir, out_dir, epoch_window)
    if ~exist(in_dir, 'dir')
        return;
    end
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    files = dir(fullfile(in_dir, '*.set'));
    for i = 1:numel(files)
        EEG = pop_loadset('filename', files(i).name, 'filepath', in_dir);
        % Reject an epoch if ANY scalp channel exceeds ¡À200 uV.
        EEG = pop_eegthresh(EEG, 1, 1:EEG.nbchan, -200, 200, epoch_window(1), epoch_window(2), 0, 1);
        % ERP baseline:
        % -200 to 0 ms
        EEG = pop_rmbase(EEG, [-200 0]);
        pop_saveset(EEG, 'filename', files(i).name, 'filepath', out_dir);
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% CUE ERP / CNV
% ========================================================================
function [CNV_amplitude, ERP_avg, epoch_times, trial_counts ] = cue_erp_analysis(data_path, channel_labels)
    files = dir(fullfile(data_path, '*.set'));
    Cond = {'S 1', 'S 2', 'S 3', 'S 4'};
    ERP_avg = [];
    trial_counts = zeros(numel(files), numel(Cond));
    epoch_times = [];
    for i = 1:numel(files)
        EEG = pop_loadset('filename', files(i).name, 'filepath', data_path);
        % Scalp:
        % explicitly select F3/Fz/F4.
        %
        % BNST/Hypothalamus:
        % channel_labels = {}, so all target-selected contacts are retained.
        if ~isempty(channel_labels)
            EEG = pop_select(EEG, 'channel', channel_labels);
        end
        for j = 1:numel(Cond)
            EEG_new = pop_epoch(EEG, Cond(j), [-0.2 1], 'epochinfo', 'yes');
            EEG_new = pop_rmbase(EEG_new, [-200 0]);
            data = double(EEG_new.data);
            % First average across selected channels,
            % then across trials.
            avg_wave = squeeze(mean(mean(data, 1), 3));
            ERP_avg(i, j, :) = avg_wave;
            trial_counts(i, j) = EEG_new.trials;
            if isempty(epoch_times)
                epoch_times = EEG_new.times;
            end
        end
    end
    % CNV:
    % 600-800 ms
    CNV_interval = find(epoch_times >= 600 & epoch_times <= 800);
    CNV_amplitude = squeeze(mean(ERP_avg(:, :, CNV_interval), 3));
end
%% ========================================================================
% LOCAL FUNCTION:
% FEEDBACK ERP / LPP
% ========================================================================
function [LPP_amplitude, ERP_avg, feedback_times ] = feedback_erp_analysis(data_path, channel_labels)
    files = dir(fullfile(data_path, '*.set'));
    ERP_avg = [];
    feedback_times = [];
    for i = 1:numel(files)
        EEG = pop_loadset('filename', files(i).name, 'filepath', data_path);
        if ~isempty(channel_labels)
            EEG = pop_select(EEG, 'channel', channel_labels);
        end
        % Six trial combinations before collapsing:
        %
        % 1 = S11 + S31
        % 2 = S12 + S32
        % 3 = S13 + S32
        % 4 = S14 + S31
        % 5 = S13 + S31
        % 6 = S14 + S32
        %
        % Later:
        %
        % Reward     = 1 + 2
        % Avoid-loss = 3 + 4
        % Loss       = 5 + 6
        data_cond = cell(1, 6);
        for ep = 1:EEG.trials
            evt = get_epoch_event_types(EEG, ep);
            if contains_pair(evt, "S 11", "S 31")
                data_cond{1}(end + 1) = ep;
            elseif contains_pair(evt, "S 12", "S 32")
                data_cond{2}(end + 1) = ep;
            elseif contains_pair(evt, "S 13", "S 32")
                data_cond{3}(end + 1) = ep;
            elseif contains_pair(evt, "S 14", "S 31")
                data_cond{4}(end + 1) = ep;
            elseif contains_pair(evt, "S 13", "S 31")
                data_cond{5}(end + 1) = ep;
            elseif contains_pair(evt, "S 14", "S 32")
                data_cond{6}(end + 1) = ep;
            end
        end
        % --------------------------------------------------------------
        % IMPORTANT:
        %
        % Store the feedback time vector while EEG still exists.
        %
        % This avoids the previous:
        %
        % clear EEG
        % times = EEG.times(times)
        %
        % error.
        % --------------------------------------------------------------
        time_idx = find(EEG.times >= -200 & EEG.times <= 2000);
        this_times = EEG.times(time_idx);
        if isempty(feedback_times)
            feedback_times = this_times;
        elseif length(feedback_times) ~= length(this_times) || any(abs(feedback_times - this_times) > 1e-10)
            error('Feedback time grids differ across subjects.');
        end
        baseline_idx = find(this_times >= -200 & this_times <= 0);
        for j = 1:6
            if isempty(data_cond{j})
                ERP_avg(i, j, :) = NaN(1, numel(time_idx));
                continue;
            end
            data = double(EEG.data(:, time_idx, data_cond{j}));
            baseline = mean(data(:, baseline_idx, :), 2);
            data = data - baseline;
            % Average selected channels and trials.
            avg_wave = squeeze(mean(mean(data, 1), 3));
            ERP_avg(i, j, :) = avg_wave;
        end
    end
    % --------------------------------------------------------------
    % Feedback condition collapse
    % --------------------------------------------------------------
    % Reward
    ERP_avg(:, 7, :) = nanmean(ERP_avg(:, [1 2], :), 2);
    % Avoid-loss
    ERP_avg(:, 8, :) = nanmean(ERP_avg(:, [3 4], :), 2);
    % Loss
    ERP_avg(:, 9, :) = nanmean(ERP_avg(:, [5 6], :), 2);
    % LPP:
    % 700-900 ms
    LPP_interval = find(feedback_times >= 700 & feedback_times <= 900);
    LPP_amplitude = squeeze(mean(ERP_avg(:, 7:9, LPP_interval), 3));
end
%% ========================================================================
% LOCAL FUNCTION:
% PREPARE FRONTAL-BNST CONNECTIVITY INPUT
% ========================================================================
function prepare_connectivity_inputs(scalp_dir, bnst_dir, output_base, phase_name, conditions, frontal_labels, min_trials)
    if ~exist(scalp_dir, 'dir') || ~exist(bnst_dir, 'dir')
        return;
    end
    scalp_files = dir(fullfile(scalp_dir, '*.set'));
    for i = 1:numel(scalp_files)
        name = scalp_files(i).name;
        % The public version assumes that scalp and BNST files belonging
        % to the same participant use the same filename.
        bnst_file = fullfile(bnst_dir, name);
        if ~exist(bnst_file, 'file')
            warning('No matching BNST file for %s; skipped.', name);
            continue;
        end
        EEG_scalp = pop_loadset('filename', name, 'filepath', scalp_dir);
        EEG_bnst = pop_loadset('filename', name, 'filepath', bnst_dir);
        % --------------------------------------------------------------
        % Sampling-rate and time-grid checks
        % --------------------------------------------------------------
        if EEG_scalp.srate ~= EEG_bnst.srate || EEG_scalp.pnts ~= EEG_bnst.pnts || length(EEG_scalp.times) ~= length(EEG_bnst.times) || any(abs(EEG_scalp.times - EEG_bnst.times) > 1e-6)
            warning('%s: scalp/BNST sampling or time grid differs; skipped.', name);
            continue;
        end
        % --------------------------------------------------------------
        % Seven frontal channels
        % --------------------------------------------------------------
        frontal_idx = find_channel_indices(EEG_scalp, frontal_labels);
        if numel(frontal_idx) ~= numel(frontal_labels)
            warning(['%s: not all seven frontal channels ' 'Fp1/Fp2/F3/F4/F7/F8/Fz are available; skipped.'], name);
            continue;
        end
        % --------------------------------------------------------------
        % Extract the urevent corresponding to the event closest to 0 ms
        % in every scalp and BNST epoch.
        % --------------------------------------------------------------
        scalp_u = get_zero_urevent_per_epoch(EEG_scalp);
        bnst_u = get_zero_urevent_per_epoch(EEG_bnst);
        valid_s = isfinite(scalp_u);
        valid_b = isfinite(bnst_u);
        idx_s_valid = find(valid_s);
        idx_b_valid = find(valid_b);
        % --------------------------------------------------------------
        % Match identical experimental events across modalities.
        % --------------------------------------------------------------
        [common_u, ia, ib ] = intersect(scalp_u(valid_s), bnst_u(valid_b), 'stable');
        if isempty(common_u)
            warning('%s: no common scalp-BNST urevents; skipped.', name);
            continue;
        end
        idx_s = idx_s_valid(ia);
        idx_b = idx_b_valid(ib);
        % --------------------------------------------------------------
        % Determine experimental condition for every matched trial.
        % --------------------------------------------------------------
        matched_condition = strings(numel(common_u), 1);
        for t = 1:numel(common_u)
            if strcmpi(phase_name, 'cue')
                matched_condition(t) = classify_cue_epoch(EEG_scalp, idx_s(t));
            else
                matched_condition(t) = classify_feedback_epoch(EEG_scalp, idx_s(t));
            end
        end
        % --------------------------------------------------------------
        % Save one regional two-channel dataset per condition.
        % --------------------------------------------------------------
        for c = 1:numel(conditions)
            keep = matched_condition == string(conditions{c});
            n = sum(keep);
            % Minimum-trial threshold:
            % at least 3 common artefact-free trials.
            if n < min_trials
                fprintf('%s | %s: %d matched trials (<%d), skipped.\n', name, conditions{c}, n, min_trials);
                continue;
            end
            s_trials = idx_s(keep);
            b_trials = idx_b(keep);
            % ----------------------------------------------------------
            % ch1:
            % seven-electrode frontal scalp mean
            % ----------------------------------------------------------
            frontal_mean = mean(double(EEG_scalp.data(frontal_idx, :, s_trials)), 1);
            % ----------------------------------------------------------
            % ch2:
            % mean of all retained target-localized BNST bipolar contacts
            % ----------------------------------------------------------
            bnst_mean = mean(double(EEG_bnst.data(:, :, b_trials)), 1);
            % Retain scalp event/epoch information because the matched
            % scalp epochs contain the correct common urevent metadata.
            EEG_out = pop_select(EEG_scalp, 'trial', s_trials);
            EEG_out.data = cat(1, frontal_mean, bnst_mean);
            EEG_out.nbchan = 2;
            EEG_out.trials = n;
            % Previous scalp ICA matrices no longer correspond to the
            % two regional mean channels.
            EEG_out.icaact = [];
            EEG_out.icawinv = [];
            EEG_out.icasphere = [];
            EEG_out.icaweights = [];
            EEG_out.icachansind = [];
            EEG_out.urchanlocs = [];
            EEG_out.chanlocs = struct('labels', {'FrontalMean7', 'BNSTMean'});
            EEG_out.setname = sprintf('%s_%s_matched', erase(name, '.set'), conditions{c});
            EEG_out = eeg_checkset(EEG_out);
            out_dir = fullfile(output_base, ['3_' conditions{c} '_cropped']);
            if ~exist(out_dir, 'dir')
                mkdir(out_dir);
            end
            pop_saveset(EEG_out, 'filename', name, 'filepath', out_dir);
            fprintf('%s | %s: saved %d matched trials.\n', name, conditions{c}, n);
        end
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% COMPUTE wPLI FOR ALL CONDITIONS IN ONE PHASE
% ========================================================================
function compute_wpli_set(base_dir, conditions, windows, window_names, f_roi, winsize, theta_band, min_trials)
    for c = 1:numel(conditions)
        prefix = conditions{c};
        data_dir = fullfile(base_dir, ['3_' prefix '_cropped']);
        if ~exist(data_dir, 'dir')
            warning('Connectivity directory missing: %s', data_dir);
            continue;
        end
        files = dir(fullfile(data_dir, '*.set'));
        if isempty(files)
            warning('No connectivity inputs in: %s', data_dir);
            continue;
        end
        % --------------------------------------------------------------
        % IMPORTANT FIX
        %
        % Each condition is saved independently.
        %
        % Dimensions:
        %
        % subjects ¡Á 1 ¡Á time-windows
        %
        % We do NOT use:
        %
        % delta_wpli_results(subj, cond_idx, win_idx)
        %
        % because that was incompatible with the later code that loads
        % column 1 from each condition-specific file.
        % --------------------------------------------------------------
        delta_wpli_results = nan(numel(files), 1, numel(windows));
        subject_ids = string({files.name})';
        for s = 1:numel(files)
            EEG = pop_loadset('filename', files(s).name, 'filepath', data_dir);
            % ----------------------------------------------------------
            % Minimum trial threshold
            % ----------------------------------------------------------
            if EEG.trials < min_trials
                warning('%s | %s: %d trials (<%d), skipped.', files(s).name, prefix, EEG.trials, min_trials);
                continue;
            end
            labels = {EEG.chanlocs.labels};
            frontal_ch = find(strcmpi(labels, 'FrontalMean7'), 1);
            bnst_ch = find(strcmpi(labels, 'BNSTMean'), 1);
            if isempty(frontal_ch) || isempty(bnst_ch)
                error(['%s does not contain FrontalMean7 and BNSTMean. ' 'Run connectivity preparation first.'], files(s).name);
            end
            Fs = EEG.srate;
            t = EEG.times / 1000;
            xtimes = t;
            % ----------------------------------------------------------
            % STFT:
            % frontal scalp
            % ----------------------------------------------------------
            [S_frontal, ~, ~, ~ ] = sub_stft(squeeze(EEG.data(frontal_ch, :, :)), xtimes, t, f_roi, Fs, winsize);
            % ----------------------------------------------------------
            % STFT:
            % BNST
            % ----------------------------------------------------------
            [S_bnst, ~, ~, ~ ] = sub_stft(squeeze(EEG.data(bnst_ch, :, :)), xtimes, t, f_roi, Fs, winsize);
            % ----------------------------------------------------------
            % Trial-wise complex cross-spectrum
            % ----------------------------------------------------------
            crossspec = S_frontal .* conj(S_bnst);
            imag_crossspec = imag(crossspec);
            % ----------------------------------------------------------
            % Weighted phase-lag index
            %
            %              |mean(Im(Sxy))|
            % wPLI = ------------------------------
            %              mean(|Im(Sxy)|)
            %
            % mean dimension = trials
            % ----------------------------------------------------------
            numerator = abs(mean(imag_crossspec, 3));
            denominator = mean(abs(imag_crossspec), 3);
            wpli = numerator ./ denominator;
            % Avoid division-by-zero values.
            wpli(denominator == 0) = NaN;
            % ----------------------------------------------------------
            % Theta:
            % 4-8 Hz
            % ----------------------------------------------------------
            theta_idx = find(f_roi >= theta_band(1) & f_roi <= theta_band(2));
            wpli_theta = nanmean(wpli(theta_idx, :), 1);
            % ----------------------------------------------------------
            % Baseline:
            % -800 to -200 ms
            % ----------------------------------------------------------
            baseline_idx = find(t >= -0.8 & t <= -0.2);
            if isempty(baseline_idx)
                error('%s lacks the -800 to -200 ms baseline.', files(s).name);
            end
            baseline = nanmean(wpli_theta(baseline_idx));
            delta_theta = wpli_theta - baseline;
            % ----------------------------------------------------------
            % Mean delta-wPLI in each post-event window
            % ----------------------------------------------------------
            for w = 1:numel(windows)
                idx = find(t >= windows{w}(1) / 1000 & t <= windows{w}(2) / 1000);
                if ~isempty(idx)
                    delta_wpli_results(s, 1, w) = nanmean(delta_theta(idx));
                end
            end
        end
        % --------------------------------------------------------------
        % Save CURRENT CONDITION only
        % --------------------------------------------------------------
        save(fullfile(base_dir, [prefix '_delta_wpli.mat']), 'delta_wpli_results', 'subject_ids', 'window_names', 'theta_band', 'winsize');
        fprintf('Saved wPLI: %s_delta_wpli.mat\n', prefix);
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% LOAD CONDITION-SPECIFIC wPLI AND ALIGN SUBJECTS
% ========================================================================
function data = load_wpli_complete_cases(base_dir, conditions, window_idx)
    T = table();
    for c = 1:numel(conditions)
        file = fullfile(base_dir, [conditions{c} '_delta_wpli.mat']);
        if ~exist(file, 'file')
            error('Missing wPLI result: %s', file);
        end
        S = load(file, 'delta_wpli_results', 'subject_ids');
        value = squeeze(S.delta_wpli_results(:, 1, window_idx));
        var_name = matlab.lang.makeValidName(conditions{c});
        Tnew = table(string(S.subject_ids(:)), value(:), 'VariableNames', {'Subject', var_name});
        if isempty(T)
            T = Tnew;
        else
            % Inner join guarantees that rows refer to the same subject
            % across all condition-specific files.
            T = innerjoin(T, Tnew, 'Keys', 'Subject');
        end
    end
    data = table2array(T(:, 2:end));
    % Complete-case repeated-measures matrix.
    data = data(all(isfinite(data), 2), :);
end
%% ========================================================================
% LOCAL FUNCTION:
% TRIAL-BY-TRIAL GLME
% ========================================================================
function [long_table, results ] = run_trial_glme(beha_dir, neural_dir, file_pattern, value_field, cond_field, cond_names, predictor_name, region_name)
    files = dir(fullfile(neural_dir, file_pattern));
    if isempty(files)
        error('No trial-wise files found in %s', neural_dir);
    end
    long_table = table();
    for i = 1:numel(files)
        % --------------------------------------------------------------
        % Subject number from filename
        % --------------------------------------------------------------
        token = regexp(files(i).name, '^BNST_Subj_(\d+)_trialwise\.mat$', 'tokens', 'once');
        if isempty(token)
            continue;
        end
        sid = str2double(token{1});
        % --------------------------------------------------------------
        % Behaviour
        % --------------------------------------------------------------
        beha_file = fullfile(beha_dir, sprintf('Rew_Go_NoGo_%02d.mat', sid));
        if ~exist(beha_file, 'file')
            continue;
        end
        B = load(beha_file);
        if isfield(B, 'Acc_new')
            ACC = double(B.Acc_new(:)) == 1;
        elseif isfield(B, 'Acc')
            ACC = double(B.Acc(:)) == 1;
        else
            continue;
        end
        % --------------------------------------------------------------
        % Trial-wise neural data
        % --------------------------------------------------------------
        N = load(fullfile(files(i).folder, files(i).name));
        if ~isfield(N, value_field) || ~isfield(N, cond_field)
            continue;
        end
        ERP = double(N.(value_field)(:));
        Cond = double(N.(cond_field)(:));
        n = min([numel(ERP), numel(Cond), numel(ACC) ]);
        if n < 2
            continue;
        end
        ERP = ERP(1:n);
        Cond = Cond(1:n);
        ACC = ACC(1:n);
        % --------------------------------------------------------------
        % Lag-1 pairing:
        %
        % ERP(t) -> Accuracy(t+1)
        % --------------------------------------------------------------
        x = ERP(1:end-1);
        y = ACC(2:end);
        c = Cond(1:end-1);
        % --------------------------------------------------------------
        % Valid trials
        % --------------------------------------------------------------
        valid = c >= 1 & c <= numel(cond_names) & isfinite(x) & isfinite(double(y));
        x = x(valid);
        y = y(valid);
        c = c(valid);
        % --------------------------------------------------------------
        % Within-subject ¡Á condition standardization
        % --------------------------------------------------------------
        z = nan(size(x));
        keep = false(size(x));
        for cid = 1:numel(cond_names)
            idx = c == cid;
            % Do not standardize very sparse cells.
            if sum(idx) < 5
                continue;
            end
            sd_cell = std(x(idx));
            if ~isfinite(sd_cell) || sd_cell == 0
                continue;
            end
            z_cell = (x(idx) - mean(x(idx)) ) / sd_cell;
            z(idx) = z_cell;
            % ¡À3 SD QC
            keep(idx) = isfinite(z_cell) & abs(z_cell) <= 3;
        end
        x = x(keep);
        y = y(keep);
        c = c(keep);
        z = z(keep);
        if numel(z) < 5
            continue;
        end
        % --------------------------------------------------------------
        % Append to long-format table
        % --------------------------------------------------------------
        nrow = numel(z);
        condition_col = string(cond_names(c));
        condition_col = condition_col(:);
        T = table(repmat(string(sprintf('%03d', sid)), nrow, 1), repmat(string(region_name), nrow, 1), c(:), condition_col, (1:nrow)', z(:), double(y(:)), 'VariableNames', {'subj', 'region', 'condID', 'condition', 'trial', predictor_name, 'Acc_n1'});
        long_table = [long_table; T ];
    end
    if height(long_table) == 0
        error('No valid trial-level records were assembled.');
    end
    long_table.subj = categorical(long_table.subj);
    results = table();
    model_conditions = [{'All'}, cond_names ];
    formula = sprintf('Acc_n1 ~ 1 + %s + (1|subj)', predictor_name);
    for c = 1:numel(model_conditions)
        cname = model_conditions{c};
        if strcmp(cname, 'All')
            D = long_table;
        else
            D = long_table(long_table.condition == string(cname), :);
        end
        if height(D) < 5
            continue;
        end
        % --------------------------------------------------------------
        % Trial-level generalized linear mixed-effects model
        % --------------------------------------------------------------
        mdl = fitglme(D, formula, 'Distribution', 'Binomial', 'Link', 'logit');
        coef = mdl.Coefficients;
        idx = strcmp(coef.Name, predictor_name);
        if ~any(idx)
            continue;
        end
        results = [results; table(string(region_name), string(cname), height(D), coef.Estimate(idx), coef.SE(idx), coef.tStat(idx), coef.pValue(idx), 'VariableNames', {'region', 'condition', 'N_trials', 'Estimate', 'SE', 'zStat', 'pValue'}) ];
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% FIND EEG CHANNEL INDICES
% ========================================================================
function idx = find_channel_indices(EEG, wanted_labels)
    labels = {EEG.chanlocs.labels};
    idx = [];
    for i = 1:numel(wanted_labels)
        this_idx = find(strcmpi(labels, wanted_labels{i}), 1);
        if ~isempty(this_idx)
            idx(end + 1) = this_idx; %#ok<AGROW>
        end
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% UREVENT AT TIME ZERO FOR EACH EPOCH
% ========================================================================
function urevent_ids = get_zero_urevent_per_epoch(EEG)
    urevent_ids = nan(EEG.trials, 1);
    for ep = 1:EEG.trials
        if ~isfield(EEG.epoch(ep), 'eventlatency') || ~isfield(EEG.epoch(ep), 'eventurevent')
            continue;
        end
        lat = to_cell(EEG.epoch(ep).eventlatency);
        ur = to_cell(EEG.epoch(ep).eventurevent);
        n = min(numel(lat), numel(ur));
        if n == 0
            continue;
        end
        lat_num = nan(1, n);
        for k = 1:n
            lat_num(k) = scalar_to_double(lat{k});
        end
        finite_idx = find(isfinite(lat_num));
        if isempty(finite_idx)
            continue;
        end
        [~, p ] = min(abs(lat_num(finite_idx)));
        zero_idx = finite_idx(p);
        urevent_ids(ep) = scalar_to_double(ur{zero_idx});
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% CUE CONDITION CLASSIFICATION
% ========================================================================
function condition = classify_cue_epoch(EEG, ep)
    type = get_zero_event_type(EEG, ep);
    switch type
        case "S 1"
            condition = "Go_to_win";
        case "S 2"
            condition = "Nogo_to_win";
        case "S 3"
            condition = "Nogo_to_avoid_loss";
        case "S 4"
            condition = "Go_to_avoid_loss";
        otherwise
            condition = "";
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% FEEDBACK CONDITION CLASSIFICATION
% ========================================================================
function condition = classify_feedback_epoch(EEG, ep)
    evt = get_epoch_event_types(EEG, ep);
    % Reward
    if contains_pair(evt, "S 11", "S 31") || contains_pair(evt, "S 12", "S 32")
        condition = "Reward";
    % Avoid loss
    elseif contains_pair(evt, "S 13", "S 32") || contains_pair(evt, "S 14", "S 31")
        condition = "Avoid_loss";
    % Loss
    elseif contains_pair(evt, "S 13", "S 31") || contains_pair(evt, "S 14", "S 32")
        condition = "Loss";
    else
        condition = "";
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% EVENT-PAIR CHECK
% ========================================================================
function tf = contains_pair(evt, a, b)
    tf = any(evt == a) && any(evt == b);
end
%% ========================================================================
% LOCAL FUNCTION:
% EVENT TYPE CLOSEST TO TIME ZERO
% ========================================================================
function event_type = get_zero_event_type(EEG, ep)
    event_type = "";
    if ~isfield(EEG.epoch(ep), 'eventlatency') || ~isfield(EEG.epoch(ep), 'eventtype')
        return;
    end
    lat = to_cell(EEG.epoch(ep).eventlatency);
    type = to_cell(EEG.epoch(ep).eventtype);
    n = min(numel(lat), numel(type));
    if n == 0
        return;
    end
    lat_num = nan(1, n);
    for k = 1:n
        lat_num(k) = scalar_to_double(lat{k});
    end
    finite_idx = find(isfinite(lat_num));
    if isempty(finite_idx)
        return;
    end
    [~, p ] = min(abs(lat_num(finite_idx)));
    zero_idx = finite_idx(p);
    event_type = normalize_event_label(type{zero_idx});
end
%% ========================================================================
% LOCAL FUNCTION:
% RETURN ALL NORMALIZED EVENT TYPES IN ONE EPOCH
% ========================================================================
function evt = get_epoch_event_types(EEG, ep)
    if ~isfield(EEG.epoch(ep), 'eventtype')
        evt = strings(0, 1);
        return;
    end
    type = to_cell(EEG.epoch(ep).eventtype);
    evt = strings(numel(type), 1);
    for k = 1:numel(type)
        evt(k) = normalize_event_label(type{k});
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% NORMALIZE EVENT LABEL
%
% Examples:
%
% 'S  1' -> 'S 1'
% ' S 31 ' -> 'S 31'
% ========================================================================
function label = normalize_event_label(value)
    if iscell(value)
        if isempty(value)
            label = "";
            return;
        end
        value = value{1};
    end
    if isnumeric(value)
        if isempty(value)
            label = "";
        else
            label = string(value(1));
        end
    else
        label = string(value);
    end
    label = strtrim(label);
    if strlength(label) > 0
        label = string(regexprep(char(label), '\s+', ' '));
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% CONVERT EEGLAB METADATA TO CELL
% ========================================================================
function C = to_cell(x)
    if iscell(x)
        C = x;
    elseif isnumeric(x) || islogical(x)
        C = num2cell(x);
    else
        C = {x};
    end
end
%% ========================================================================
% LOCAL FUNCTION:
% ROBUST SCALAR -> DOUBLE CONVERSION
% ========================================================================
function value = scalar_to_double(x)
    value = NaN;
    if iscell(x)
        if isempty(x)
            return;
        end
        x = x{1};
    end
    if isnumeric(x) || islogical(x)
        if ~isempty(x)
            value = double(x(1));
        end
    elseif ischar(x) || isstring(x)
        tmp = str2double(x);
        if isfinite(tmp)
            value = double(tmp);
        end
    end
end
function [S, P, F, U] = sub_stft(x, xtimes, t, f, Fs, winsize, wintype, detrend_opt, padvalue, algm_opt)
% This sub-function is used to estimate time-varying complex spectrum using
% short-time Fourier transform (STFT)
% Note that it is only used for multi-channel EEG data.
% /Input/
% x: the original data samples (Time Points x Channels)
% xtimes: the time axis of the original data
% t: evaluated time points in STFT
% f: evaluated frequency bins in STFT
% Fs: sampling rate
% winsize: window size (NOTE: the unit is sec)
% wintype: window type (default: hanning window)
% detrend_opt: detrend or not ('1' for detrend is default, '0' for not)
% padvalue: the pad value used for padding data (default: '0'; See matlab function 'padarray')
% algm_opt: choose 'fft' algorithm (normal and default) or 'goertzel' algorithm (fast)
% /Output/
% S: complex time-frequency value
% U: a constant to normalize the power
% P: squared magnitude without phase
% F: phase information
fprintf('\nShort-time Fourier Transform: ')
%% Parameters
if nargin<7;  wintype = 'hann'; end;    % default window type is 'hann'
if nargin<8;  detrend_opt = 1; end      % detrend (1, default) the data or not (0)
if nargin<9;  padvalue = 0; end;        % default padding value is 0
if nargin<10; algm_opt = 'fft'; end;    % default option for algorithm is 'fft' (for varying window)
if size(x,1)==1; x = x.'; end; % transpose data if the 1st dimension (time) is 1
N_Trials = size(x,2); % number of trials
N_T = length(t);
N_F = length(f);
fprintf('%d Time Points x %d Frequency Bins x %d Trials\n',N_T,N_F,N_Trials);
S = single(zeros(N_F,N_T,N_Trials));
fprintf('Processing...     ')
if length(winsize)==1
    L = round(winsize*Fs/2); % half of window size (points)
    h = L*2+1; %  window size (points)
    win = window(wintype,h); % window (one trial)
    if ismember(0,win); win = window(wintype,h+2); win = win(find(win~=0)); end % remove zeros points in the window
    W = repmat(win,1,N_Trials); % window (all trials)
    U = win'*win;  % compensates for the power of the window
    % index of time points in time-frequency domain
    dt = t(2)-t(1); % time interval (uniform step)
    [junk,t_idx_min] = min(abs(xtimes-t(1)));
    [junk,t_idx_max] = min(abs(xtimes-t(end)));
    t_idx = t_idx_min:round(dt*Fs):t_idx_max;
    % index of time points in time-frequency domain
    df = f(2)-f(1); % frequency step (uniform step)
    nfft = round(Fs/df) * max(1,2^(nextpow2(h/round(Fs/df)))); % points of FFT
    f_full = Fs/2*linspace(0,1,round(nfft/2)+1);
    [junk,f_idx_min] = min(abs(f_full-f(1)));
    [junk,f_idx_max] = min(abs(f_full-f(end)));
    f_idx = f_idx_min:max(1,2^(nextpow2(h/round(Fs/df)))):f_idx_max;
    if numel(f_idx)>numel(f); f_idx = f_idx(1:end-1); end
    % Pad x (default mode is "zero")
    if detrend_opt; x = detrend(x); end; % Remove linear trends
    X = padarray(x, L, padvalue);        % padding data
    if detrend_opt; X = detrend(X); end; % Remove linear trends
    % STFT
    for n=1:N_T
        fprintf('\b\b\b\b%3.0f%%',n/N_T*100)
        X_n = X(t_idx(n)+[0:h-1],:);
        if detrend_opt; X_n = detrend(X_n); end; % Remove linear trends
        S_n = fft(X_n.*W,nfft,1);
        S(:,n,:) = S_n(f_idx,:) / sqrt(U);
    end
    S2 = S.*conj(S);
    P = S2/Fs;
    F = S./sqrt(S2);
    fprintf('  Done!\n')
    %% //////////////////////////////////////////////////// %%
else % winsize is a vector
    winsize(find(winsize*Fs<1)) = 10/Fs; % minimum points is 11
    winsize(find(winsize<10/Fs)) = 10/Fs; % minimum points is 11
    fprintf('\n')
    for fi=1:length(f)
        fprintf('Frequency Bins (%03g): %04.1f >>     ',length(f),f(fi))
        L = round(winsize(fi)*Fs/2); % half of window size (points)
        h = L*2+1; %  window size (points)
        win = window(wintype,h); % window (one trial)
        if ismember(0,win); win = window(wintype,h+2); win = win(find(win~=0)); end % remove zeros points in the window
        W = repmat(win,1,N_Trials); % window (all trials)
        U(fi,1) = win'*win;  % compensates for the power of the window
        % index of time points in time-frequency domain
        dt = t(2)-t(1); % time interval (uniform step)
        [junk,t_idx_min] = min(abs(xtimes-t(1)));
        [junk,t_idx_max] = min(abs(xtimes-t(end)));
        t_idx = t_idx_min:round(dt*Fs):t_idx_max;
        % index of time points in time-frequency domain
        df = f(2)-f(1); % frequency step (uniform step)
        nfft = round(Fs/df) * max(1,2^(nextpow2(h/round(Fs/df)))); % points of FFT
        f_full = Fs/2*linspace(0,1,round(nfft/2)+1);
        [junk,f_idx_min] = min(abs(f_full-f(1)));
        [junk,f_idx_max] = min(abs(f_full-f(end)));
        f_idx = f_idx_min:max(1,2^(nextpow2(h/round(Fs/df)))):f_idx_max;
        if numel(f_idx)>numel(f); f_idx = f_idx(1:end-1); end
        % Pad x (default mode is "zero")
        if detrend_opt; x = detrend(x); end; % Remove linear trends
        X = padarray(x, L, padvalue);        % padding data
        if detrend_opt; X = detrend(X); end; % Remove linear trends
        % STFT
        for n=1:N_T
            fprintf('\b\b\b\b%3.0f%%',n/N_T*100)
            X_n = X(t_idx(n)+[0:h-1],:);
            if detrend_opt; X_n = detrend(X_n); end; % Remove linear trends
            if strcmp(algm_opt,'fft') % fft
                S_n = fft(X_n.*W,nfft,1);
                S(fi,n,:) = S_n(f_idx(fi),:) / sqrt(U(fi));
            elseif strcmp(algm_opt,'dtft') % DTFT
                S(fi,n,:) = sub_dtft(X_n,f(fi),Fs) / sqrt(U(fi));
            elseif strcmp(algm_opt,'goertzel') % goertzel
            	k = round(f(fi)/Fs*h);
                S(fi,n,:) = goertzel(X_n,k+1) / sqrt(U(fi));
            end
        end % n
        fprintf('\n')
    end % fi
end
S2 = S.*conj(S);
P = S2/Fs;
F = S./sqrt(S2);
fprintf('Done!\n')
end
