function metrics = eval_metrics(artifact, denoised, reference, Fs, varargin)
% EVAL_METRICS  Metrics for EEG artifact removal quality assessment
%
% Metrics are computed per channel.
% Channel-wise values (before / after) are stored together with
% the median across channels.
%
% Metrics:
% (1) RMSE (gamma)
% (1b) Relative RMSE (RRMSE)
% (2) PSD Distortion (rho, dB) – overall band
% (3) PSD Distortion per frequency band
% (4) MAE per Frequency Band (spectral)
% (5) Relative MAE (RMAE) per Frequency Band (spectral)

% Parse options
p = inputParser;
p.addParameter('Band', [1 45], @(x)isnumeric(x)&&numel(x)==2);
p.addParameter('WelchWin', 0.5, @(x)isnumeric(x)&&isscalar(x)&&x>0);
p.addParameter('WelchOverlap', 50, @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<100);
p.addParameter('MinLength', 'shortest', @(x)ischar(x)||isscalar(x));
p.parse(varargin{:});

Band         = p.Results.Band;
welchWin     = p.Results.WelchWin;
welchOverlap = p.Results.WelchOverlap;
minLength    = p.Results.MinLength;

% Input validation
assert(size(artifact,1) == size(denoised,1));
assert(size(reference,1) == size(artifact,1));
assert(Fs > 0);

C = size(artifact,1);

% Temporal alignment
if ischar(minLength) && strcmp(minLength,'shortest')
    N = min([size(artifact,2), size(denoised,2), size(reference,2)]);
else
    N = minLength;
end

artifact  = artifact(:,1:N);
denoised  = denoised(:,1:N);
reference = reference(:,1:N);

% Welch parameters
max_win_samples   = floor(N*0.9);
welch_win_samples = min(round(welchWin*Fs), max_win_samples);

nfft     = max(256, 2^nextpow2(welch_win_samples));
welch_w  = hamming(welch_win_samples);
welch_ov = round(numel(welch_w)*welchOverlap/100);

% Helper functions
rmse  = @(x,y) sqrt(mean((x-y).^2,2,'omitnan'));
rrmse = @(x,y) sqrt( ...
    sum((x-y).^2,2,'omitnan') ./ max(sum(y.^2,2,'omitnan'),eps) );

% (1) RMSE
RMSE.before = rmse(artifact, reference);
RMSE.after  = rmse(denoised, reference);

% (1b) Relative RMSE
RRMSE.before = rrmse(artifact, reference);
RRMSE.after  = rrmse(denoised, reference);

% PSD estimation
[PSD_art,f] = pwelch(artifact', welch_w, welch_ov, nfft, Fs);
PSD_art = PSD_art';
PSD_rec = pwelch(denoised', welch_w, welch_ov, nfft, Fs)';
PSD_ref = pwelch(reference', welch_w, welch_ov, nfft, Fs)';

bandMask = (f>=Band(1)) & (f<=Band(2));
psd_floor = 1e-12;

% (2) PSD Distortion – overall
LSD.before = zeros(1,C);
LSD.after  = zeros(1,C);

for ch = 1:C
    logB = 10*log10((PSD_art(ch,bandMask)+psd_floor)./(PSD_ref(ch,bandMask)+psd_floor));
    logA = 10*log10((PSD_rec(ch,bandMask)+psd_floor)./(PSD_ref(ch,bandMask)+psd_floor));
    LSD.before(ch) = sqrt(mean(logB.^2,'omitnan'));
    LSD.after(ch)  = sqrt(mean(logA.^2,'omitnan'));
end

% Frequency bands
bands.delta = [0.5 4];
bands.theta = [4 8];
bands.alpha = [8 12];
bands.beta  = [12 30];
bands.gamma = [30 48.5];

band_names = fieldnames(bands);

% Band-wise metrics
for b = 1:numel(band_names)
    name = band_names{b};
    br   = bands.(name);
    mask = (f>=br(1)) & (f<=br(2));
    
    rho.before  = zeros(1,C);
    rho.after   = zeros(1,C);
    mae.before  = zeros(1,C);
    mae.after   = zeros(1,C);
    rmae.before = zeros(1,C);
    rmae.after  = zeros(1,C);
    
    for ch = 1:C
        Pref = PSD_ref(ch,mask);
        Part = PSD_art(ch,mask);
        Prec = PSD_rec(ch,mask);
        
        rho.before(ch) = sqrt(mean((10*log10((Part+psd_floor)./(Pref+psd_floor))).^2,'omitnan'));
        rho.after(ch)  = sqrt(mean((10*log10((Prec+psd_floor)./(Pref+psd_floor))).^2,'omitnan'));
        
        mae.before(ch) = mean(abs(Part-Pref),'omitnan');
        mae.after(ch)  = mean(abs(Prec-Pref),'omitnan');
        
        rmae.before(ch) = sum(abs(Part-Pref),'omitnan') / max(sum(abs(Pref),'omitnan'),eps);
        rmae.after(ch)  = sum(abs(Prec-Pref),'omitnan') / max(sum(abs(Pref),'omitnan'),eps);
    end
    var_name_rho = ['rho_' name];
    metrics.(var_name_rho).median_before  = median(rho.before,'omitnan');
    metrics.(var_name_rho).median_after = median(rho.after,'omitnan');

    var_name_mae = ['mae_' name];
    metrics.(var_name_mae).median_before  = median(mae.before,'omitnan');
    metrics.(var_name_mae).median_after = median(mae.after,'omitnan');

    var_name_rmae = ['rmae_' name];
    metrics.(var_name_rmae).median_before = median(rmae.before,'omitnan');
    metrics.(var_name_rmae).median_after = median(rmae.after,'omitnan');
end

% Store global metrics
% metrics.rmse.median_before = median(RMSE.before,'omitnan');
% metrics.rmse.median_after = median(RMSE.after,'omitnan');

metrics.rrmse.values_before = RRMSE.before;
metrics.rrmse.values_after  = RRMSE.after;

metrics.rrmse.median_before = median(RRMSE.before,'omitnan');
metrics.rrmse.median_after  = median(RRMSE.after,'omitnan');


metrics.rrmse.median_before = median(RRMSE.before,'omitnan');
metrics.rrmse.median_after = median(RRMSE.after,'omitnan');

metrics.rhoall.median_before = median(LSD.before,'omitnan');
metrics.rhoall.median_after = median(LSD.after,'omitnan');

% Store Parameters
metrics.params.Fs = Fs;
metrics.params.Band = Band;
metrics.params.FrequencyBands = bands;
metrics.params.SignalLength = N;
metrics.params.NumChannels = C;

end
