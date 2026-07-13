close all; clear; clc;
% merge table results
root_path = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260525_共定位统计\共定位统计';
sub_sample_dirs = [    
    "8N_8wg16_JF549",...
    "8N_flag_JF549",...
    "8N_S2P_JF549",...
    "8N_S5P_JF549",...
    "11_flag_JF549",...
    "CDK9_JF549",...
    "INTS3_JF549",...
    "INTS5-R488-1.0_JF549",...
    "INTS6-R488-1.0_JF549",...
    "SSB1_JF549",...
];

merge_T = table();
for i = 1:length(sub_sample_dirs)
    sample_T = readtable(fullfile(root_path,sub_sample_dirs(i),'coloc_results_Coloc2_substractBackground25px','Coloc2_batch_results.csv'));
    sample_T.sample_shortname = repmat(sub_sample_dirs(i), height(sample_T), 1);
    merge_T = vertcat(merge_T,sample_T);    
end

writetable(merge_T,fullfile(root_path,'merged_colocalization_coloc2_aligned.csv'))

%%
% ================== Pearson Plot (Sorted) ================== %
sub_T = merge_T(:,{'sample_shortname', 'PearsonR_NoThreshold','PearsonR_AboveThreshold'});

% 1. Identify unique samples
unique_samples = unique(sub_T.sample_shortname);
num_samples = length(unique_samples);

% 2. Extract data arrays into a cell array per sample to calculate stats
raw_groups = cell(1, num_samples);
group_means = zeros(1, num_samples);

for i = 1:num_samples
    % Extract data points belonging strictly to the current sample
    sample_data = sub_T.PearsonR_NoThreshold(sub_T.sample_shortname == unique_samples(i));
    % Strip out any potential NaN values from Coloc 2 failures
    raw_groups{i} = sample_data(~isnan(sample_data));
    % Calculate temporary mean for sorting
    group_means(i) = mean(raw_groups{i});
end

% 3. SORT: From large to small (descending order)
[sorted_means, sort_idx] = sort(group_means, 'descend');
col_data = raw_groups(sort_idx);                  % Reordered raw data points
sorted_samples = unique_samples(sort_idx);        % Reordered sample text labels

% 4. Calculate definitive stats based on sorted groups
y_mean = sorted_means;
y_std  = cellfun(@std, col_data);
y_len  = cellfun(@length, col_data);
y_sem  = y_std ./ sqrt(y_len);

% 5. Build categorical X-axis respecting the sorted order
x = categorical(sorted_samples);
x = reordercats(x, string(sorted_samples)); 

fig1 = figure; 
hold on; 

% 6. Plot the summary bars and error bars
bar(x, y_mean, 'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 2);  
ylabel('Pearson R (mean \pm SEM)', 'FontSize', 16); 
errorbar(x, y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); 

% 7. Overlay individual single-cell data points using jitter
xCenter = 1:num_samples; 
spread = 0.3; 

for i = 1:num_samples
    allData = col_data{i}; 
    
    % Jitter data points around the center of each sorted bar
    plot(rand(size(allData))*spread - (spread/2) + xCenter(i), allData, 'k.', 'MarkerSize', 5)
end

% 8. Adjust layout formats
ax = gca; 
ax.FontSize = 12; 
ax.LineWidth = 0.5; 
ax.XAxis.TickLabelRotation = 45;  
ax.TickLabelInterpreter = 'none';  
ax.XColor = 'k'; 
ax.YColor = 'k';   
ax.PlotBoxAspectRatio = [1 1 1]; % Adjusted width slightly to comfortably fit all 10 samples
ax.YLim = [0.4, 1]; % Pearson R ranges strictly from 0 to 1; adjusted to show full range

hold off;


%%
% ================== Pearson Plot (Sorted) ================== %
sub_T = merge_T(:,{'sample_shortname', 'SpearmanRankCorrelation'});

% 1. Identify unique samples
unique_samples = unique(sub_T.sample_shortname);
num_samples = length(unique_samples);

% 2. Extract data arrays into a cell array per sample to calculate stats
raw_groups = cell(1, num_samples);
group_means = zeros(1, num_samples);

for i = 1:num_samples
    % Extract data points belonging strictly to the current sample
    sample_data = sub_T.SpearmanRankCorrelation(sub_T.sample_shortname == unique_samples(i));
    % Strip out any potential NaN values from Coloc 2 failures
    raw_groups{i} = sample_data(~isnan(sample_data));
    % Calculate temporary mean for sorting
    group_means(i) = mean(raw_groups{i});
end

% 3. SORT: From large to small (descending order)
[sorted_means, sort_idx] = sort(group_means, 'descend');
col_data = raw_groups(sort_idx);                  % Reordered raw data points
sorted_samples = unique_samples(sort_idx);        % Reordered sample text labels

% 4. Calculate definitive stats based on sorted groups
y_mean = sorted_means;
y_std  = cellfun(@std, col_data);
y_len  = cellfun(@length, col_data);
y_sem  = y_std ./ sqrt(y_len);

% 5. Build categorical X-axis respecting the sorted order
x = categorical(sorted_samples);
x = reordercats(x, string(sorted_samples)); 

fig1 = figure; 
hold on; 

% 6. Plot the summary bars and error bars
bar(x, y_mean, 'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 2);  
ylabel('SpearmanRankCorrelation (mean \pm SEM)', 'FontSize', 16); 
errorbar(x, y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); 

% 7. Overlay individual single-cell data points using jitter
xCenter = 1:num_samples; 
spread = 0.3; 

for i = 1:num_samples
    allData = col_data{i}; 
    
    % Jitter data points around the center of each sorted bar
    plot(rand(size(allData))*spread - (spread/2) + xCenter(i), allData, 'k.', 'MarkerSize', 5)
end

% 8. Adjust layout formats
ax = gca; 
ax.FontSize = 12; 
ax.LineWidth = 0.5; 
ax.XAxis.TickLabelRotation = 45;  
ax.TickLabelInterpreter = 'none';  
ax.XColor = 'k'; 
ax.YColor = 'k';   
ax.PlotBoxAspectRatio = [1 1 1]; % Adjusted width slightly to comfortably fit all 10 samples
ax.YLim = [0.4, 1]; % Pearson R ranges strictly from 0 to 1; adjusted to show full range

hold off;


%% Object-based colocalization implying intensity correlation coefficient based analysis

close all; clear; clc;
% merge table results
root_path = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260525_共定位统计\共定位统计_上传';
sub_sample_dirs = [
    "8N_8wg16_JF549",...
    "8N_flag_JF549",...
    "8N_S2P_JF549",...
    "8N_S5P_JF549",...
    "11_flag_JF549",...
    "CDK9_JF549",...
    "INTS3_JF549",...
    "INTS5-R488-1.0_JF549",...
    "INTS6-R488-1.0_JF549",...
    "SSB1_JF549",...
];


merge_T = table();

for i = 1:length(sub_sample_dirs)
    csv_path = fullfile(root_path, sub_sample_dirs(i), ...
        'aligned_cropped_clusters_per_cell', ...
        'nMDP_colocalization_results', ...
        'nMDP_cluster_colocalization_results.csv');

    sample_T = readtable(csv_path, 'VariableNamingRule', 'preserve','Delimiter','comma');

    % Normalize columns that may be read inconsistently across CSV files
    sample_T.Warning = string(sample_T.Warning);
    sample_T.Status = string(sample_T.Status);
    sample_T.sample_shortname = repmat(sub_sample_dirs(i), height(sample_T), 1);

    if i == 1
        merge_T = sample_T;
    else
        merge_T = vertcat(merge_T, sample_T);
    end
end

writetable(merge_T,fullfile(root_path,'merged_colocalization_nMDP_aligned.csv'))

clc;
merge_T = table();

for i = 1:length(sub_sample_dirs)
    csv_path = fullfile(root_path, sub_sample_dirs(i), ...
        'aligned_cropped_clusters_per_cell', ...
        'cluster_number_stats', ...
        'Nuclei.csv');

    sample_T = readtable(csv_path, 'VariableNamingRule', 'preserve','Delimiter','comma');

    % Normalize columns that may be read inconsistently across CSV files    
    sample_T.sample_shortname = repmat(sub_sample_dirs(i), height(sample_T), 1);

    if ismember('FileName_raw_488', sample_T.Properties.VariableNames)
        sample_T = renamevars(sample_T,'FileName_raw_488','FileName_raw_other');
        sample_T = renamevars(sample_T,'PathName_raw_488','PathName_raw_other');
        sample_T = renamevars(sample_T,'Children_Cluster_C488_Count','Children_Cluster_other_Count');
    elseif ismember('FileName_raw_638', sample_T.Properties.VariableNames)
        sample_T = renamevars(sample_T,'FileName_raw_638','FileName_raw_other');
        sample_T = renamevars(sample_T,'PathName_raw_638','PathName_raw_other');
        sample_T = renamevars(sample_T,'Children_Cluster_C638_Count','Children_Cluster_other_Count');
    end

    if i == 1
        merge_T = sample_T;
    else
        merge_T = vertcat(merge_T, sample_T);
    end
end

writetable(merge_T,fullfile(root_path,'merged_clusterNumber_nMDP_aligned.csv'))

%%
root_path = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260525_共定位统计\共定位统计_上传';
merge_T = readtable(fullfile(root_path,'merged_clusterNumber_nMDP_aligned.csv'));

% ================== clusterNumPerCell ================== %
% 1. Automatically calculate Mean, Std, and Count grouped by sub_sample_dirs
% This handles any number of duplicate rows per sample condition smoothly
stats_T = groupsummary(merge_T, 'sample_shortname', {'mean', 'std'}, 'Children_Cluster_C561_Count');

% 2. Extract statistics and compute SEM
y_mean = stats_T.mean_Children_Cluster_C561_Count;
y_std  = stats_T.std_Children_Cluster_C561_Count;
y_len  = stats_T.GroupCount;
y_sem  = y_std ./ sqrt(y_len);

% 3. Maintain original cell array order for your x-axis categories
unique_dirs = stats_T.sample_shortname; 
x = categorical(unique_dirs); 
x = reordercats(x, unique_dirs);  

fig3 = figure; hold on;

% 4. Plot Mean Bar Chart
bar(x, y_mean, 'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 2);  
ylabel('Cluster # Per Cell', 'FontSize', 20); 

% 5. Overlay SEM Error Bars
errorbar(x, y_mean, y_sem, '.', 'Color', 'k', 'LineWidth', 1); 

% 6. Map and Jitter Individual Cell Data Points to Their Corresponding Bars
spread = 0.2; 
for i = 1:length(unique_dirs)
    % Find rows in the original table that belong to the current condition
    match_idx = strcmp(merge_T.sample_shortname, unique_dirs{i});
    allData = merge_T.Children_Cluster_C561_Count(match_idx);
    
    % Generate jittered X coordinates centered exactly on the current bar index (i)
    xJitter = i + (rand(size(allData)) - 0.5) * spread;
    
    % Plot raw data points for this specific condition
    plot(xJitter, allData, 'k.', 'MarkerSize', 8); 
end

% 7. Adjust Layout Formatting
ax = gca; 
ax.FontSize = 12; 
ax.LineWidth = 0.5; 
ax.XAxis.TickLabelRotation = 45;  
ax.TickLabelInterpreter = 'none';  
ax.XColor = 'k'; 
ax.YColor = 'k';   
ax.PlotBoxAspectRatio = [1 1 1]; 

hold off;

%%
% ================== nMDP overlap and Icorr plots from merged CSVs ================== %
root_path = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260525_共定位统计\共定位统计_上传';

nMDP_T = readtable(fullfile(root_path, 'merged_colocalization_nMDP_aligned - Copy.csv'), ...
    'VariableNamingRule', 'preserve');
cluster_T = readtable(fullfile(root_path, 'merged_clusterNumber_nMDP_aligned - Copy.csv'), ...
    'VariableNamingRule', 'preserve');

if height(nMDP_T) ~= height(cluster_T)
    error('The nMDP table (%d rows) and cluster-number table (%d rows) do not have the same number of rows.', ...
        height(nMDP_T), height(cluster_T));
end

validRows = nMDP_T.Valid == 1 & ...
            cluster_T.Valid == 1 & ...
            cluster_T.Children_Cluster_C561_Count ~= 0;
nMDP_T = nMDP_T(validRows, :);
nMDP_T.sample_shortname = string(nMDP_T.sample_shortname);

metricsToPlot = ["ChannelAOverlapPct", "ChannelBOverlapPct", "Icorr"];
yLabels = ["C561 clusters overlapped by other channel (%)", ...
           "Other-channel clusters overlapped by C561 (%)", ...
           "Icorr"];
yLimits = {[0 100], [0 100], [0 1]};

for iMetric = 1:numel(metricsToPlot)
    metricName = metricsToPlot(iMetric);
    plotGroupedBarWithJitter(nMDP_T, metricName, yLabels(iMetric), yLimits{iMetric});
end

%%
% ================== Group-level correlations between nMDP metrics ================== %
plotGroupedLinearRegressionWithSEM(nMDP_T, ...
    'ChannelAOverlapPct', 'ChannelBOverlapPct', ...
    'C561 clusters overlapped by other channel (%)', ...
    'Other-channel clusters overlapped by C561 (%)', ...
    [0 100], [0 100]);

plotGroupedLinearRegressionWithSEM(nMDP_T, ...
    'ChannelAOverlapPct', 'Icorr', ...
    'C561 clusters overlapped by other channel (%)', ...
    'Icorr', ...
    [0 100], [0 1]);

plotGroupedLinearRegressionWithSEM(nMDP_T, ...
    'ChannelBOverlapPct', 'Icorr', ...
    'Other-channel clusters overlapped by C561 (%)', ...
    'Icorr', ...
    [0 100], [0 1]);

%%


function plotGroupedBarWithJitter(T, metricName, yLabelText, yLimits)
    metricName = char(metricName);
    yLabelText = char(yLabelText);

    sub_T = T(:, {'sample_shortname', metricName});
    sub_T.sample_shortname = string(sub_T.sample_shortname);
    unique_samples = unique(sub_T.sample_shortname, 'stable');
    num_samples = length(unique_samples);

    raw_groups = cell(1, num_samples);
    group_means = nan(1, num_samples);

    for i = 1:num_samples
        sample_data = sub_T.(metricName)(sub_T.sample_shortname == unique_samples(i));
        raw_groups{i} = sample_data(~isnan(sample_data));
        group_means(i) = mean(raw_groups{i}, 'omitnan');
    end

    [sorted_means, sort_idx] = sort(group_means, 'descend');
    col_data = raw_groups(sort_idx);
    sorted_samples = unique_samples(sort_idx);

    y_mean = sorted_means;
    y_std = cellfun(@std, col_data);
    y_len = cellfun(@numel, col_data);
    y_sem = y_std ./ sqrt(y_len);

    x = categorical(sorted_samples);
    x = reordercats(x, string(sorted_samples));

    figure;
    hold on;

    bar(x, y_mean, 'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 2);
    errorbar(x, y_mean, y_sem, '.', 'Color', 'k', 'LineWidth', 1);

    xCenter = 1:num_samples;
    spread = 0.3;
    for i = 1:num_samples
        allData = col_data{i};
        plot(rand(size(allData)) * spread - (spread / 2) + xCenter(i), allData, ...
            'k.', 'MarkerSize', 8);
    end

    ylabel(yLabelText, 'FontSize', 16);
    title(metricName, 'Interpreter', 'none');

    ax = gca;
    ax.FontSize = 12;
    ax.LineWidth = 0.5;
    ax.XAxis.TickLabelRotation = 45;
    ax.TickLabelInterpreter = 'none';
    ax.XColor = 'k';
    ax.YColor = 'k';
    ax.PlotBoxAspectRatio = [1 1 1];
    ax.YLim = yLimits;

    hold off;
end

function plotGroupedLinearRegressionWithSEM(T, xMetric, yMetric, xLabelText, yLabelText, xLimits, yLimits)
    T.sample_shortname = string(T.sample_shortname);
    sampleNames = unique(T.sample_shortname, 'stable');

    xMean = nan(numel(sampleNames), 1);
    yMean = nan(numel(sampleNames), 1);
    xSEM = nan(numel(sampleNames), 1);
    ySEM = nan(numel(sampleNames), 1);
    nCells = zeros(numel(sampleNames), 1);

    for i = 1:numel(sampleNames)
        idx = T.sample_shortname == sampleNames(i);
        xData = T.(xMetric)(idx);
        yData = T.(yMetric)(idx);
        valid = ~isnan(xData) & ~isnan(yData);
        xData = xData(valid);
        yData = yData(valid);

        nCells(i) = numel(xData);
        xMean(i) = mean(xData, 'omitnan');
        yMean(i) = mean(yData, 'omitnan');
        xSEM(i) = std(xData) ./ sqrt(nCells(i));
        ySEM(i) = std(yData) ./ sqrt(nCells(i));
    end

    validGroups = nCells >= 2 & ~isnan(xMean) & ~isnan(yMean);
    sampleNames = sampleNames(validGroups);
    xMean = xMean(validGroups);
    yMean = yMean(validGroups);
    xSEM = xSEM(validGroups);
    ySEM = ySEM(validGroups);
    nCells = nCells(validGroups);

    if numel(xMean) < 2
        warning('Not enough sample groups to fit %s vs %s.', yMetric, xMetric);
        return;
    end

    fitCoeff = polyfit(xMean, yMean, 1);
    xFit = linspace(min(xMean), max(xMean), 100);
    yFit = polyval(fitCoeff, xFit);

    R = corr(xMean, yMean, 'Rows', 'complete');
    R2 = R ^ 2;

    figure;
    hold on;

    errorbar(xMean, yMean, ySEM, ySEM, xSEM, xSEM, 'ko', ...
        'MarkerFaceColor', 'w', ...
        'MarkerSize', 7, ...
        'LineWidth', 1);
    for i = 1:numel(xMean)
        text(xMean(i)+1, yMean(i)+0.03, " " + sampleNames(i), ...
            'Interpreter', 'none', ...
            'FontSize', 12, ...
            'VerticalAlignment', 'middle');
    end
    plot(xFit, yFit, 'r-', 'LineWidth', 2);

    xlabel(xLabelText, 'FontSize', 16);
    ylabel(yLabelText, 'FontSize', 16);
    title(sprintf('Group means: %s vs %s', yMetric, xMetric), 'Interpreter', 'none');

    ax = gca;
    ax.FontSize = 12;
    ax.LineWidth = 0.5;
    ax.XColor = 'k';
    ax.YColor = 'k';
    ax.PlotBoxAspectRatio = [1 1 1];
    ax.XLim = xLimits;
    ax.YLim = yLimits;

    text(0.05, 0.95, ...
        sprintf('y = %.4fx + %.4f\nR = %.3f, R^2 = %.3f\ngroups = %d', ...
        fitCoeff(1), fitCoeff(2), R, R2, numel(xMean)), ...
        'Units', 'normalized', ...
        'VerticalAlignment', 'top', ...
        'FontSize', 12, ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k');

    hold off;
end
