% ESP Card Color Task Analysis: d' and ROC Curves
% Signal Detection Theory Analysis for Extrasensory Perception
% Multi-Participant Support with File Selection Dialog
% No Statistics Toolbox Required
% Author: Analysis script for card color prediction
% Date: November 5, 2025

clear; clc; close all;

%% Load and prepare data
fprintf('========================================\n');
fprintf('ESP CARD COLOR PREDICTION ANALYSIS\n');
fprintf('========================================\n\n');

% Open dialog to select multiple CSV files
[filenames, pathname] = uigetfile({'*.csv','CSV Files (*.csv)'}, ...
    'Select participant data files', 'MultiSelect', 'on');

if isequal(filenames, 0)
    error('No files selected. Please select at least one CSV file.');
end

% Handle single vs multiple file selections
if ischar(filenames)
    filenames = {filenames}; % convert to cell array for consistency
end

% Load and combine all selected files
data = [];
for f = 1:length(filenames)
    fullpath = fullfile(pathname, filenames{f});
    temp_data = readtable(fullpath);
    
    % Convert all columns to consistent types (cell arrays for strings)
    varNames = temp_data.Properties.VariableNames;
    for v = 1:length(varNames)
        if isnumeric(temp_data.(varNames{v})) || islogical(temp_data.(varNames{v}))
            % Keep numeric/logical as is
        elseif iscell(temp_data.(varNames{v}))
            % Already cell array
        else
            % Convert to cell array
            temp_data.(varNames{v}) = cellstr(string(temp_data.(varNames{v})));
        end
    end
    
    % Extract participant ID from filename
    % Expected format: participantname.csv or participantname_date.csv
    [~, fname, ~] = fileparts(filenames{f});
    parts = strsplit(fname, '_');
    participant_id = parts{1};
    temp_data.participant = repmat({participant_id}, height(temp_data), 1);
    
    data = [data; temp_data];
end

fprintf('Loaded data from %d participant(s)\n', length(unique(data.participant)));
fprintf('Total trials: %d\n\n', height(data));

%% Prepare Data for Analysis
% Create signal/noise designation (red = signal, black = noise)
data.trial_type = cell(height(data), 1);
for i = 1:height(data)
    if strcmp(data.Reference_color{i}, 'red')
        data.trial_type{i} = 'signal';
    else
        data.trial_type{i} = 'noise';
    end
end

% Create response designation
data.response = cell(height(data), 1);
for i = 1:height(data)
    if strcmp(data.Prediction_color{i}, 'red')
        data.response{i} = 'y';  % Said "signal" (red)
    else
        data.response{i} = 'n';  % Said "noise" (black)
    end
end

% Get unique participants
participants = unique(data.participant);
nParticipants = length(participants);

%% Compute d' for each participant
fprintf('=== d'' Analysis by Participant ===\n\n');
all_dprime_results = table();

for p = 1:nParticipants
    participant_id = participants{p};
    participant_data = data(strcmp(data.participant, participant_id), :);
    
    fprintf('Participant: %s\n', participant_id);
    
    % Separate signal and noise trials
    signal_trials = participant_data(strcmp(participant_data.trial_type, 'signal'), :);
    noise_trials = participant_data(strcmp(participant_data.trial_type, 'noise'), :);
    
    fprintf('  Signal trials: %d, Noise trials: %d\n', ...
        height(signal_trials), height(noise_trials));
    
    % Calculate hits and false alarms
    n_hits = sum(strcmp(signal_trials.response, 'y'));
    n_signal = height(signal_trials);
    n_fa = sum(strcmp(noise_trials.response, 'y'));
    n_noise = height(noise_trials);
    
    % Calculate hit rate and false alarm rate
    hit_rate = n_hits / n_signal;
    fa_rate = n_fa / n_noise;
    
    % Apply correction for extreme values
    if hit_rate == 1, hit_rate = 1 - 1/(2*n_signal); end
    if hit_rate == 0, hit_rate = 1/(2*n_signal); end
    if fa_rate == 1, fa_rate = 1 - 1/(2*n_noise); end
    if fa_rate == 0, fa_rate = 1/(2*n_noise); end
    
    % Calculate d' and criterion
    z_hit = sqrt(2) * erfinv(2*hit_rate - 1);
    z_fa = sqrt(2) * erfinv(2*fa_rate - 1);
    dprime = z_hit - z_fa;
    criterion = -0.5 * (z_hit + z_fa);
    
    % Store results
    all_dprime_results = [all_dprime_results; table({participant_id}, n_signal, n_noise, ...
        hit_rate, fa_rate, dprime, criterion, ...
        'VariableNames', {'Participant', 'N_Signal', 'N_Noise', ...
        'HitRate', 'FARate', 'dPrime', 'Criterion'})];
    
    fprintf('  d'' = %.3f, c = %.3f (HR=%.3f, FAR=%.3f)\n\n', ...
        dprime, criterion, hit_rate, fa_rate);
end

%% Average d' across participants
fprintf('=== Average d'' Across Participants ===\n');
avg_dprime = mean(all_dprime_results.dPrime);
sem_dprime = std(all_dprime_results.dPrime) / sqrt(nParticipants);
avg_criterion = mean(all_dprime_results.Criterion);
sem_criterion = std(all_dprime_results.Criterion) / sqrt(nParticipants);
avg_hr = mean(all_dprime_results.HitRate);
sem_hr = std(all_dprime_results.HitRate) / sqrt(nParticipants);
avg_far = mean(all_dprime_results.FARate);
sem_far = std(all_dprime_results.FARate) / sqrt(nParticipants);

fprintf('d'' = %.3f ± %.3f (SEM)\n', avg_dprime, sem_dprime);
fprintf('Criterion = %.3f ± %.3f (SEM)\n', avg_criterion, sem_criterion);
fprintf('Hit Rate = %.3f ± %.3f (SEM)\n', avg_hr, sem_hr);
fprintf('False Alarm Rate = %.3f ± %.3f (SEM)\n\n', avg_far, sem_far);

%% ROC Analysis for Each Participant
fprintf('=== ROC Analysis by Participant ===\n\n');
allParticipantROCs = cell(nParticipants, 1);
all_aucs = zeros(nParticipants, 1);

for p = 1:nParticipants
    participant_id = participants{p};
    participant_data = data(strcmp(data.participant, participant_id), :);
    
    signal_trials = participant_data(strcmp(participant_data.trial_type, 'signal'), :);
    noise_trials = participant_data(strcmp(participant_data.trial_type, 'noise'), :);
    
    % Create criterion values
    signal_trials.criterionValue = zeros(height(signal_trials), 1);
    noise_trials.criterionValue = zeros(height(noise_trials), 1);
    
    for i = 1:height(signal_trials)
        if strcmp(signal_trials.response{i}, 'y')
            signal_trials.criterionValue(i) = signal_trials.Confidence(i);
        else
            signal_trials.criterionValue(i) = -signal_trials.Confidence(i);
        end
    end
    
    for i = 1:height(noise_trials)
        if strcmp(noise_trials.response{i}, 'y')
            noise_trials.criterionValue(i) = noise_trials.Confidence(i);
        else
            noise_trials.criterionValue(i) = -noise_trials.Confidence(i);
        end
    end
    
    % Define all possible criterion values
    possibleCriteria = [6, 5, 4, 3, 2, 1, -1, -2, -3, -4, -5, -6];
    
    % Only use criteria that actually appear in the data
    actualCriteria = [];
    for c = 1:length(possibleCriteria)
        if any(signal_trials.criterionValue == possibleCriteria(c)) || ...
           any(noise_trials.criterionValue == possibleCriteria(c))
            actualCriteria = [actualCriteria; possibleCriteria(c)];
        end
    end
    
    % Calculate ROC points
    nCriteria = length(actualCriteria);
    hitRate = zeros(nCriteria, 1);
    falseAlarmRate = zeros(nCriteria, 1);
    
    for i = 1:length(actualCriteria)
        threshold = actualCriteria(i);
        hits = sum(signal_trials.criterionValue >= threshold);
        hitRate(i) = hits / height(signal_trials);
        falseAlarms = sum(noise_trials.criterionValue >= threshold);
        falseAlarmRate(i) = falseAlarms / height(noise_trials);
    end
    
    % Calculate AUC using trapezoidal rule
    [falseAlarmRate_sorted, sortIdx] = sort(falseAlarmRate);
    hitRate_sorted = hitRate(sortIdx);
    
    auc = 0;
    for i = 1:length(falseAlarmRate_sorted)-1
        width = falseAlarmRate_sorted(i+1) - falseAlarmRate_sorted(i);
        height_avg = (hitRate_sorted(i) + hitRate_sorted(i+1)) / 2;
        auc = auc + width * height_avg;
    end
    
    all_aucs(p) = auc;
    
    % Store results
    allParticipantROCs{p}.hitRate = hitRate;
    allParticipantROCs{p}.falseAlarmRate = falseAlarmRate;
    allParticipantROCs{p}.auc = auc;
    allParticipantROCs{p}.name = participant_id;
    
    fprintf('Participant %s: AUC = %.3f\n', participant_id, auc);
end

avg_auc = mean(all_aucs);
sem_auc = std(all_aucs) / sqrt(nParticipants);
fprintf('\nAverage AUC: %.3f ± %.3f (SEM)\n\n', avg_auc, sem_auc);

%% Calculate Averaged ROC Curve
commonFARate = linspace(0, 1, 100);
interpolatedHitRates = zeros(nParticipants, length(commonFARate));

for p = 1:nParticipants
    fa = allParticipantROCs{p}.falseAlarmRate;
    hr = allParticipantROCs{p}.hitRate;
    
    % Sort to ensure monotonic for interpolation
    [fa_sorted, idx] = sort(fa);
    hr_sorted = hr(idx);
    
    % Remove duplicate FA rates (keep the one with higher hit rate)
    [fa_unique, ~, ic] = unique(fa_sorted, 'stable');
    hr_unique = zeros(length(fa_unique), 1);
    for i = 1:length(fa_unique)
        hr_unique(i) = max(hr_sorted(ic == i));
    end
    
    % Add endpoints if not present
    if fa_unique(1) > 0
        fa_unique = [0; fa_unique];
        hr_unique = [0; hr_unique];
    end
    if fa_unique(end) < 1
        fa_unique = [fa_unique; 1];
        hr_unique = [hr_unique; 1];
    end
    
    % Interpolate
    interpolatedHitRates(p, :) = interp1(fa_unique, hr_unique, commonFARate, 'linear');
end

% Average across participants
avgHitRate = mean(interpolatedHitRates, 1);
semHitRate = std(interpolatedHitRates, 0, 1) / sqrt(nParticipants);

%% Create Comprehensive Visualization
figure('Position', [50, 50, 1400, 900]);

% Plot 1: Individual ROC Curves
subplot(2, 3, 1);
colors = lines(nParticipants);
hold on;
for p = 1:nParticipants
    [fa_sorted, sortIdx] = sort(allParticipantROCs{p}.falseAlarmRate);
    hr_sorted = allParticipantROCs{p}.hitRate(sortIdx);
    
    plot(fa_sorted, hr_sorted, 'o-', ...
         'LineWidth', 2, 'MarkerSize', 6, ...
         'Color', colors(p,:), 'MarkerFaceColor', colors(p,:), ...
         'DisplayName', sprintf('%s (%.3f)', allParticipantROCs{p}.name, ...
                               allParticipantROCs{p}.auc));
end
plot([0, 1], [0, 1], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Chance');
grid on;
xlabel('False Alarm Rate', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Hit Rate', 'FontSize', 12, 'FontWeight', 'bold');
title('Individual ROC Curves', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'southeast', 'FontSize', 8);
axis square;
xlim([0 1]); ylim([0 1]);
set(gca, 'FontSize', 11);
hold off;

% Plot 2: Averaged ROC Curve with Error Bars
subplot(2, 3, 2);
plot(commonFARate, avgHitRate, 'b-', 'LineWidth', 3);
hold on;
fill([commonFARate, fliplr(commonFARate)], ...
     [avgHitRate + semHitRate, fliplr(avgHitRate - semHitRate)], ...
     'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot([0, 1], [0, 1], 'k--', 'LineWidth', 1.5);
grid on;
xlabel('False Alarm Rate', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Hit Rate', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Averaged ROC (n=%d)\nAUC = %.3f ± %.3f', nParticipants, avg_auc, sem_auc), ...
      'FontSize', 14, 'FontWeight', 'bold');
axis square;
xlim([0 1]); ylim([0 1]);
set(gca, 'FontSize', 11);
hold off;

% Plot 3: Individual d' values
subplot(2, 3, 3);
bar(1:nParticipants, all_dprime_results.dPrime, 'FaceColor', [0.3 0.6 0.9]);
hold on;
yline(0, 'k--', 'LineWidth', 1.5);
yline(avg_dprime, 'r-', 'LineWidth', 2, 'DisplayName', 'Mean');
set(gca, 'XTick', 1:nParticipants, 'XTickLabel', participants, 'XTickLabelRotation', 45);
ylabel('d''', 'FontSize', 12, 'FontWeight', 'bold');
title('Individual Sensitivity (d'')', 'FontSize', 14, 'FontWeight', 'bold');
grid on;
legend('Location', 'best');
set(gca, 'FontSize', 11);
hold off;

% Plot 4: Average d' with error bars
subplot(2, 3, 4);
bar(1, avg_dprime, 'FaceColor', [0.3 0.6 0.9]);
hold on;
errorbar(1, avg_dprime, sem_dprime, 'k.', 'LineWidth', 2, 'CapSize', 10);
yline(0, 'k--', 'LineWidth', 1.5);
set(gca, 'XTick', 1, 'XTickLabel', {'Overall'});
ylabel('d''', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Average d'' ± SEM\n%.3f ± %.3f', avg_dprime, sem_dprime), ...
      'FontSize', 14, 'FontWeight', 'bold');
grid on;
set(gca, 'FontSize', 11);
hold off;

% Plot 5: Hit Rate and False Alarm Rate
subplot(2, 3, 5);
bar_data = [avg_hr, avg_far];
bar_errors = [sem_hr, sem_far];
b = bar(bar_data, 'FaceColor', 'flat');
b.CData(1,:) = [0.2 0.8 0.2];
b.CData(2,:) = [0.8 0.2 0.2];
hold on;
errorbar(1:2, bar_data, bar_errors, 'k.', 'LineWidth', 2, 'CapSize', 10);
set(gca, 'XTickLabel', {'Hit Rate', 'False Alarm'});
ylabel('Rate', 'FontSize', 12, 'FontWeight', 'bold');
title('Average Performance ± SEM', 'FontSize', 14, 'FontWeight', 'bold');
ylim([0 1]);
grid on;
set(gca, 'FontSize', 11);
hold off;

% Plot 6: AUC by Participant
subplot(2, 3, 6);
bar(1:nParticipants, all_aucs, 'FaceColor', [0.8 0.4 0.2]);
hold on;
yline(0.5, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Chance');
yline(avg_auc, 'r-', 'LineWidth', 2, 'DisplayName', 'Mean');
set(gca, 'XTick', 1:nParticipants, 'XTickLabel', participants, 'XTickLabelRotation', 45);
ylabel('AUC', 'FontSize', 12, 'FontWeight', 'bold');
title('Individual AUC Values', 'FontSize', 14, 'FontWeight', 'bold');
ylim([0 1]);
grid on;
legend('Location', 'best');
set(gca, 'FontSize', 11);
hold off;

sgtitle('ESP Card Color Prediction - Multi-Participant Analysis', ...
        'FontSize', 16, 'FontWeight', 'bold');

%% Statistical Summary
fprintf('========================================\n');
fprintf('SUMMARY STATISTICS\n');
fprintf('========================================\n');
fprintf('Number of participants: %d\n', nParticipants);
fprintf('Total trials: %d\n', height(data));
fprintf('\nAverage Performance:\n');
fprintf('  d'' = %.3f ± %.3f (SEM)\n', avg_dprime, sem_dprime);
fprintf('  AUC = %.3f ± %.3f (SEM)\n', avg_auc, sem_auc);
fprintf('  Hit Rate = %.3f ± %.3f (SEM)\n', avg_hr, sem_hr);
fprintf('  FA Rate = %.3f ± %.3f (SEM)\n', avg_far, sem_far);
fprintf('  Criterion = %.3f ± %.3f (SEM)\n', avg_criterion, sem_criterion);

% Simple t-test against chance (d' = 0)
t_stat = avg_dprime / sem_dprime;
df = nParticipants - 1;
fprintf('\nTest against chance (d'' = 0):\n');
fprintf('  t(%d) = %.3f\n', df, t_stat);

if abs(t_stat) > 3
    fprintf('  Result: Highly significant (p < 0.01)\n');
elseif abs(t_stat) > 2
    fprintf('  Result: Significant (p < 0.05)\n');
else
    fprintf('  Result: Not significant\n');
end

%% Save Results
writetable(all_dprime_results, 'esp_individual_results.csv');

summary_table = table(avg_dprime, sem_dprime, avg_auc, sem_auc, ...
    avg_hr, sem_hr, avg_far, sem_far, avg_criterion, sem_criterion, ...
    'VariableNames', {'Mean_dPrime', 'SEM_dPrime', 'Mean_AUC', 'SEM_AUC', ...
    'Mean_HitRate', 'SEM_HitRate', 'Mean_FARate', 'SEM_FARate', ...
    'Mean_Criterion', 'SEM_Criterion'});
writetable(summary_table, 'esp_average_results.csv');

% Save ROC data
roc_table = table(commonFARate', avgHitRate', semHitRate', ...
    'VariableNames', {'FalseAlarmRate', 'HitRate', 'SEM'});
writetable(roc_table, 'esp_averaged_roc.csv');

fprintf('\n========================================\n');
fprintf('Analysis complete!\n');
fprintf('Results saved to:\n');
fprintf('  - esp_individual_results.csv\n');
fprintf('  - esp_average_results.csv\n');
fprintf('  - esp_averaged_roc.csv\n');
fprintf('========================================\n');