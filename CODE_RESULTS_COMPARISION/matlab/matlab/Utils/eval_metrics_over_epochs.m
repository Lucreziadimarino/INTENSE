function metrics_overall = eval_metrics_over_epochs( ...
        contaminated_epochs, cleaned_epochs, reference_epochs, Fs)
% ================================================================
% EVAL_METRICS_OVER_EPOCHS (COMPUTATION ONLY)
% ---------------------------------------------------------------
% Computes artifact-removal metrics per epoch and aggregates
% mean ± std across epochs.
%
% INPUTS:
%   contaminated_epochs : cell {Ne} of [C × N]
%   cleaned_epochs      : cell {Ne} of [C × N]
%   reference_epochs    : cell {Ne} of [C × N]
%   Fs                  : sampling frequency (Hz)
%
% OPTIONAL INPUTS (Name-Value):
%   'OutputFolder' : folder where metrics_overall.mat is saved
%
% OUTPUT:
%   metrics_overall : struct with aggregated + per-epoch metrics
% ================================================================

%% ================= INPUT PARSING ===============================
% p = inputParser;
% addParameter(p, 'OutputFolder', '', @ischar);
% addParameter(p, 'segment_type', '', @ischar);
% parse(p, varargin{:});
% 
% outFolder = p.Results.OutputFolder;
% segment_type = p.Results.segment_type;

%% ================= BASIC CHECKS ================================
Ne = numel(cleaned_epochs);

if Ne == 0
    error('No epochs supplied.');
end

if numel(contaminated_epochs) ~= Ne || numel(reference_epochs) ~= Ne
    error('Epoch cell arrays must have the same length.');
end

%% ================= METRIC FIELDS ===============================
metric_fields = {'rho_delta','rho_theta','rho_alpha', 'rho_beta','rho_gamma', ...
                 'mae_delta','mae_theta','mae_alpha', 'mae_beta','mae_gamma', ...  
                 'rmae_delta','rmae_theta','rmae_alpha', 'rmae_beta','rmae_gamma', ...  
                 'rmse', 'rrmse', 'rhoall'};

metrics_per_epoch = cell(Ne,1);

%% ================= PER-EPOCH METRICS ===========================
for ep = 1:Ne

    artifact  = contaminated_epochs{ep};
    denoised  = cleaned_epochs{ep};
    reference = reference_epochs{ep};

    % enforce [C × N]
    if size(artifact,1) > size(artifact,2)
        artifact  = artifact';
        denoised  = denoised';
        reference = reference';
    end

    metrics_per_epoch{ep} = eval_metrics( ...
        artifact, denoised, reference, Fs);
end

%% ================= AGGREGATION ================================
% for m = 1:numel(metric_fields)
% 
%     field = metric_fields{m};
% 
%     vec_before = zeros(Ne,1);
%     vec_after  = zeros(Ne,1);
% 
%     for ep = 1:Ne
%         epm = metrics_per_epoch{ep}.(field);
%         vec_before(ep) = epm.median_before;
%         vec_after(ep)  = epm.median_after;
%     end
% 
%     metrics_overall.(field).median_before      = median(vec_before);
%     metrics_overall.(field).median_after       = median(vec_after);

%     metrics_overall.(field).mean_before      = mean(vec_before);
%     metrics_overall.(field).mean_after       = mean(vec_after);
% 
%     metrics_overall.(field).std_before      = std(vec_before);
%     metrics_overall.(field).std_after       = std(vec_after);
% end

for m = 1:numel(metric_fields)

    field = metric_fields{m};

    vec_before = zeros(Ne,1);
    vec_after  = zeros(Ne,1);

    raw_before = cell(Ne,1);
    raw_after  = cell(Ne,1);

    for ep = 1:Ne
        epm = metrics_per_epoch{ep}.(field);

        vec_before(ep) = epm.median_before;
        vec_after(ep)  = epm.median_after;

        if isfield(epm,'values_before')
            raw_before{ep} = epm.values_before;
        else
            raw_before{ep} = [];
        end

        if isfield(epm,'values_after')
            raw_after{ep} = epm.values_after;
        else
            raw_after{ep} = [];
        end
    end

    metrics_overall.(field).per_epoch_median_before = vec_before;
    metrics_overall.(field).per_epoch_median_after  = vec_after;

    metrics_overall.(field).raw_per_epoch_before = raw_before;
    metrics_overall.(field).raw_per_epoch_after  = raw_after;

    metrics_overall.(field).median_before = median(vec_before,'omitnan');
    metrics_overall.(field).median_after  = median(vec_after,'omitnan');
end
%% ================= METADATA ===================================
metrics_overall.per_epoch  = metrics_per_epoch;
metrics_overall.num_epochs = Ne;
metrics_overall.Fs         = Fs;

% ================= SAVE (OPTIONAL) =============================
% if ~isempty(outFolder)
%     if ~exist(outFolder,'dir'), mkdir(outFolder); end
%     if strcmp(segment_type,'all')==1
%         save(fullfile(outFolder,'metrics_overall.mat'), 'metrics_overall');
%     elseif strcmp(segment_type,'art')==1
%         save(fullfile(outFolder,'metrics_overall_art_seg.mat'), 'metrics_overall');
%     else
%         save(fullfile(outFolder,'metrics_overall_clean_seg.mat'), 'metrics_overall');
%     end
% end

end
