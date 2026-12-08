%% Upload filtered Data
addpath('C:\Users\rache\Desktop\Algorithms\matlab\Utils')
addpath('C:\Users\rache\Desktop\Documents\Matlab Utils\eeglab2022.1')
eeglab nogui;
clear; clc;

mainDataFolder  = 'Data';
subjectList = {'Sub1'};

mainOutFolder  = 'C:\Users\rache\Desktop\Algorithms\matlab\VMDResults\';

resampFreq = 250; % Hz
ep_length = 1; % s 
hop_length = 0.1; % s
% ASR parameters
k = 10;      % ASR cutoff
w = 0.5;     % ASR window

for s=1:numel(subjectList)
%     s=5;

    subj = subjectList{s};
    fprintf('\nProcessing %s...\n', subj);

    file_contaminated   = fullfile(mainDataFolder, subj, sprintf('contaminated_data_filt_resamp%d.edf', resampFreq));
    file_rest  = fullfile(mainDataFolder, subj, sprintf('rest_data_filt_resamp%d.edf', resampFreq));
    
    EEG_contaminated   = pop_biosig(file_contaminated);   EEG_contaminated  = eeg_checkset(EEG_contaminated);
    EEG_rest  = pop_biosig(file_rest);  EEG_rest  = eeg_checkset(EEG_rest);
    
    % Extract channels × samples
    contaminated_data   = EEG_contaminated.data;
    rest_data  = EEG_rest.data;

    reference = rest_data;
    artifact  = contaminated_data;
    all_data_filt = [reference artifact];
    fs = EEG_rest.srate;
    cal_int = 1:size(reference,2);              % calibration = rest_data samples

    outFolder = fullfile(mainOutFolder,'PreProcessed_Data',subj,sprintf('buffer_%ss', string(ep_length)));
    if ~exist(outFolder, 'dir')
        mkdir(outFolder);
    end

    % VMD + ASR
    [cleaned_signal, latency_cal_asr, latency_epoch, latency_mean, cleaned_epochs] = ...
        vmd_asr_realtime_simulated( ...
            all_data_filt', cal_int, k, fs, w, ep_length, hop_length, outFolder);

    denoised = cleaned_signal';

    EEGclean = eeg_emptyset;
    EEGclean.data   = denoised;
    EEGclean.srate  = fs;
    EEGclean.nbchan = size(denoised,1);
    EEGclean.pnts   = size(denoised,2);
    EEGclean.trials = 1;
    EEGclean = eeg_checkset(EEGclean);

    outfile = fullfile(outFolder, 'data_union_resampled_buffer_clean_rt.edf');

    pop_writeeeg(EEGclean, outfile, 'TYPE','EDF');
    fprintf('    Saved: %s\n', outfile);

    %%%%%%%%%%%%%% Alignment %%%%%%%%%%%%%%%%%%%

    hop = 0.1*fs; % 25 samples
    delay_samples = fs*ep_length + round(hop/2) - 1;


    cleaned_signal_aligned   = cleaned_signal;
    rest_data_aligned        = rest_data(:, delay_samples+1:end)';
    contaminated_aligned     = contaminated_data(:, delay_samples+1:end)';
    N = min([
        size(cleaned_signal_aligned,1), ...
        size(rest_data_aligned,1), ...
        size(contaminated_aligned,1)
    ]);

    cleaned_signal_aligned = cleaned_signal_aligned(1:N-2*fs,:);
    rest_data_aligned      = rest_data_aligned(1:N-2*fs,:);
    contaminated_aligned   = contaminated_aligned(1:N-2*fs,:);
    
    % Loading info about srtifact segments
    load(fullfile(mainDataFolder, subj, 'artifact_info.mat'));
    artifact_pos = artifact_info.position_samples;
    
    % Shift artifact positions to aligned time reference
    artifact_pos_aligned = artifact_pos - delay_samples;
    N = size(rest_data_aligned,1);

    % Keep artifacts that have at least one valid sample
    valid = artifact_pos_aligned(:,2) >= 1;
    artifact_pos_aligned = artifact_pos_aligned(valid,:);
    
    % Clip to signal boundaries
    artifact_pos_aligned(:,1) = max(artifact_pos_aligned(:,1), 1);
    artifact_pos_aligned(:,2) = min(artifact_pos_aligned(:,2), N);

    artifact_mask = false(N,1);

    for k = 1:size(artifact_pos_aligned,1)
        artifact_mask(artifact_pos_aligned(k,1):artifact_pos_aligned(k,2)) = true;
    end
    
    clean_mask = ~artifact_mask;

    artifact_segments = struct();
    artifact_segments.rest         = {};
    artifact_segments.contaminated = {};
    artifact_segments.cleaned      = {};
    artifact_segments.sample_idx   = {};
    
    for k = 1:size(artifact_pos_aligned,1)
    
        idx = round(artifact_pos_aligned(k,1)):ceil(artifact_pos_aligned(k,2));
    
        artifact_segments.rest{end+1} = rest_data_aligned(idx,:);
        artifact_segments.contaminated{end+1} = contaminated_aligned(idx,:);
        artifact_segments.cleaned{end+1} = cleaned_signal_aligned(idx,:);
        artifact_segments.sample_idx{end+1} = idx;
    end

    clean_segments = struct();
    clean_segments.rest         = {};
    clean_segments.contaminated = {};
    clean_segments.cleaned      = {};
    clean_segments.sample_idx   = {};
    
    cc = bwconncomp(clean_mask);
    
    for i = 1:cc.NumObjects
        idx = cc.PixelIdxList{i};

        clean_segments.rest{end+1} = rest_data_aligned(idx,:);
        clean_segments.contaminated{end+1} = contaminated_aligned(idx,:);
        clean_segments.cleaned{end+1} = cleaned_signal_aligned(idx,:);
        clean_segments.sample_idx{end+1} = idx;
    end

    % ----------------------------------------------------
    %  METRICS
    % ----------------------------------------------------
    metrics_overall_art_seg = eval_metrics_over_epochs( ...
    artifact_segments.contaminated, artifact_segments.cleaned, artifact_segments.rest, fs);

    metrics_overall_clean_seg = eval_metrics_over_epochs( ...
    clean_segments.contaminated, clean_segments.cleaned, clean_segments.rest, fs);

    save(fullfile(outFolder, ...
        sprintf('metrics_overall_art_seg.mat')), ...
        'metrics_overall_art_seg');
    
    save(fullfile(outFolder, ...
        sprintf('metrics_overall_clean_seg.mat')), ...
        'metrics_overall_clean_seg');


    %%%%%%%%%%%%%%%%% Plot %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    t = (0:N-1)/fs;
    fig = figure('Visible','on');
    plot(t, rest_data_aligned(:,1), 'LineWidth', 1); hold on;
    plot(t, contaminated_aligned(:,1), 'LineWidth', 1);
    plot(t, cleaned_signal_aligned(:,1), 'LineWidth', 1);
    xlabel('Time (s)', 'FontSize', 14);
    ylabel('Amplitude (\muV)', 'FontSize', 14);
    legend({'Reference Signal', ...
            'Contaminated Signal', ...
            'Cleaned Signal'}, ...
            'Location','best');

    figFolder = fullfile(outFolder,'Figures');
    if ~exist(figFolder, 'dir')
        mkdir(figFolder);
    end
    saveas(fig, fullfile(figFolder, ...
        sprintf('timeseries.png')));
    close(fig);
end