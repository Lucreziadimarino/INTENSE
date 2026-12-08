function [cleaned_signal, latency_cal_asr, latency_vmd_chunks, ...
          latency_vmd_mean, cleaned_epochs] = ...
          vmd_asr_realtime_simulated(signal, cal_int, k, samp_r, w, ep_length, hop_length, outDir)

% function [cleaned_signal, latency_cal_asr, latency_vmd_chunks, ...
%           latency_vmd_mean, contaminated_epochs, cleaned_epochs, reference_epochs] = ...
%           vmd_asr_realtime_simulated(signal, cal_int, k, samp_r, w, ep_length, hop_length, outDir)

%   VMD + ASR REAL-TIME SIMULATED (CAUSAL)
%   - Sliding FIFO buffer (ring buffer)
%   - VMD + ASR applied on the full buffer
% Inputs: signal = original EEG signal with (#samplings*#channels) dimensions
%         cal_int = calibration interval for ASR. It shoud be a
%         one-dimesional array containing the indices of the samples of signal matrix 
%         to be used for calibration.
%         k = cut-off parameter for ASR
%         samp_r = sampling rate of the original signal
%         w = width of the sliding window for ASR
% Outputs: cleaned signal = cleaned signal obtained from the vmd+ASR at
% each chunck
% latency_cal_asr = latency of calibration step of asr
% latency_vmd_chunks = latency of vmd for each chunck
% latency_vmd_mean = mean of latency of vmd over chuncks
% cleaned_epochs = clean chuncks
% contaminated_epochs = chuncks corresponding to contaminated signal
% reference_epochs = chuncks corresponding to reference signal

% DEFAULT PARAMETERS 
if isempty(w)
    w = 0.5;
end

if ~exist(outDir,'dir')
    mkdir(outDir);
end

nbchan = size(signal,2);

% BUFFER PARAMETERS 
epoch_real  = ep_length*samp_r;                 % 1 s stable output
ext         = round(samp_r/4);         % 0.25 s extension
buffer_len  = epoch_real + ext;        % total buffer
%hop         = round(hop_length * samp_r);     % 100 ms hop
hop         = hop_length * samp_r;     % 100 ms hop

% SIGNAL SPLITTING
% Calibration (artifact-free)
cal_signal  = signal(cal_int, :);

% Data processed in simulated real-time
proc_signal = signal(length(cal_int)+1:end, :);
N_proc      = size(proc_signal,1);

% OUTPUT INITIALIZATION
cleaned_signal = zeros(N_proc, nbchan);
latency_vmd_chunks = [];
idx_out = 1;

% Per-chunk storage
cleaned_epochs      = {};
% contaminated_epochs = {};
% reference_epochs    = {};


% 1) ASR CALIBRATION USING VMD MODES
StateA = cell(nbchan,1);
t_asr_cal = tic;

for ch = 1:nbchan
    cal_ch = cal_signal(:,ch);

    % VMD decomposition on calibration data
    u_cal = vmd(cal_ch');

    % ASR calibration on VMD modes
    StateA{ch} = asr_calibrate(u_cal', samp_r, k);
end

latency_cal_asr = toc(t_asr_cal);
f = w / 2;

% 2) REAL-TIME SIMULATED PROCESSING LOOP
buffer   = zeros(buffer_len, nbchan);
buffer_ref   = zeros(buffer_len, nbchan);
buf_fill = 0;
idx      = 1;
chunk_id = 1;

while idx + hop - 1 <= N_proc
    
    % Incoming chunk (stream simulation)
    new_chunk = proc_signal(idx:idx+hop-1, :);
    new_chunk_ref = cal_signal(idx:idx+hop-1,:);

    % Initial buffer filling
    if buf_fill < buffer_len
        buffer(buf_fill+1:buf_fill+hop, :) = new_chunk;
        buffer_ref(buf_fill+1:buf_fill+hop, :) = new_chunk_ref;
        buf_fill = buf_fill + hop;
        idx = idx + hop;
    end

    % FIFO buffer update
    buffer = [buffer(hop+1:end, :); new_chunk];
    buffer_ref = [buffer_ref(hop+1:end, :); new_chunk_ref];

    % VMD + ASR processing
    t_chunk = tic;
    buffer_clean = zeros(buffer_len, nbchan);

    for ch = 1:nbchan
        sig_ch = buffer(:,ch);

        % VMD decomposition
        u_ep = vmd(sig_ch');

        % ASR on VMD modes
        u_clean = asr_process(u_ep', samp_r, StateA{ch}, w, f);

        % Signal reconstruction
        rec_sig = sum(u_clean, 1)';

        Lr = length(rec_sig);
        Lb = buffer_len;

        if Lr >= Lb
            buffer_clean(:,ch) = rec_sig(end-Lb+1:end);
        else
            buffer_clean(:,ch) = [zeros(Lb-Lr,1); rec_sig];
        end
    end

    latency_vmd_chunks(chunk_id) = toc(t_chunk);

    % Causal output (last hop only) 
    clean_chunk = buffer_clean(end-hop+1:end, :);

    cleaned_signal(idx_out:idx_out+hop-1, :) = clean_chunk;

    % STORE PER-BUFFER DATA 
    
    % Contaminated and Reference buffers
%     contaminated_epochs{chunk_id} = buffer(end-buffer_len+1:end, :); % input to VMD+ASR
%     reference_epochs{chunk_id} = buffer_ref(end-buffer_len+1:end, :);

    % Cleaned buffer (output of VMD+ASR)
    cleaned_epochs{chunk_id} = buffer_clean;

    % Index upload
    idx_out = idx_out + hop;
    idx     = idx + hop;
    chunk_id = chunk_id + 1;
end

%         t = (0:size(reference_epochs{1,1},1)-1)/fs;
%         figure(1);
%         subplot(3,1,1)
%         plot(t, reference_epochs{1,13}(1:end,1), 'LineWidth', 1); %hold on;
%         subplot(3,1,2)
%         plot(t, contaminated_epochs{1,13}(1:end,1), 'LineWidth', 1);
%         %plot(t + 4.2*ext/fs, cleaned_signal(1:end,1)', 'LineWidth', 1);
%         subplot(3,1,3)
%         plot(t, cleaned_epochs{1,13}(1:end,1), 'LineWidth', 1);


% ======================================================================
% 3) MEAN PROCESSING LATENCY
% ======================================================================
latency_vmd_mean = mean(latency_vmd_chunks);

% SAVE RESULTS
save(fullfile(outDir, 'cleaned_signal.mat'),'cleaned_signal','-v7.3');
save(fullfile(outDir, 'latency_vmd_chunks.mat'),'latency_vmd_chunks','-v7.3');
save(fullfile(outDir, 'latency_vmd_mean.mat'),'latency_vmd_mean','-v7.3');
save(fullfile(outDir, 'latency_cal_asr.mat'),'latency_cal_asr','-v7.3');
save(fullfile(outDir, 'cleaned_epochs.mat'),'cleaned_epochs','-v7.3');

% save(fullfile(outDir, 'contaminated_epochs.mat'),'contaminated_epochs','-v7.3');
% save(fullfile(outDir, 'reference_epochs.mat'),'reference_epochs','-v7.3');

end

% figure(); plot(cleaned_signal(4250:5750,1)); hold on; plot(proc_signal(4250:5750,1)); legend;