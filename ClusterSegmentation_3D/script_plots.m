% This version is the latest, which contains a summary table easier for
% statistics

% Zuhui Wang, 2025/11/25

%% ======================Live-cell imaged in Live-SR, using stained nucleus protein to select nucleus ==============================
%% Live-SR cluster barplot: prepare results
close all;clear;clc;

% parent_folder = 'C:\Users\Zuhui\Downloads\ChenFei_INTAC_temp\20251030_confocal_JF549_S5P_HaloRPB1\JF549 S5P cluster-number; cluster-intensity; total-intensity_Zuhui\FP\result488';
% types = ["FP0hr","FP1hr","FP3hr"];exclude_cell_idx = {[],[],[]};

parent_folder = 'C:\Users\Zuhui\Downloads\ChenFei_INTAC_temp\20251030_confocal_JF549_S5P_HaloRPB1\JF549 S5P cluster-number; cluster-intensity; total-intensity_Zuhui\NVP2\result561';
types = ["NVP2-0min","NVP2-30min","NVP2-60min"];exclude_cell_idx = {[],[],[]};

% parent_folder = 'C:\Users\Zuhui\Downloads\ChenFei_INTAC_temp\20251030_confocal_JF549_S5P_HaloRPB1\JF549 S5P cluster-number; cluster-intensity; total-intensity_Zuhui\TPL\result488';
% types = ["TPL0min","TPL30min","TPL60min"];exclude_cell_idx = {[],[],[]};

raw_tab1 = readtable(fullfile(parent_folder,'Nuclei.csv'));
raw_tab2 = readtable(fullfile(parent_folder,'Cluster.csv'));

voxel_unit = 0.06*0.06*0.2; % unit um^3/voxel

for itype = 1:length(types)       
    clusterNumPerCell = [];
    clusterVolPerCell = [];
    clusterIntensityPerCell = [];
    imageIdxOfCell = [];
    nuclearIdxOfCell = [];    

    % Assuming raw_tab is your table and FileName_raw is a cell array column
    fileNames = raw_tab1.FileName_raw;

    % Use the contains function to create a logical index of rows containing 'DMSO'
    sampleIndices = contains(fileNames, types(itype));

    % Get the row indices where 'DMSO' is found
    rowIndex = find(sampleIndices);       

    % Exclude specific indices for the current type
    if itype <= length(exclude_cell_idx) && ~isempty(exclude_cell_idx{itype})
        % Remove elements at positions specified by exclude_cell_idx{itype}
        exclude_indices = exclude_cell_idx{itype}; % Assuming these are positions in rowIndex
        rowIndex(exclude_indices) = [];
    end
    tab_cell = raw_tab1(rowIndex,:);

    result.cellIntensity{itype} = raw_tab1.Intensity_IntegratedIntensity_raw(rowIndex);      
    % result.cellVolumn{itype} = raw_tab1.AreaShape_Volume(rowIndex).*voxel_unit;
    result.PathName{itype} = raw_tab1.PathName_raw(rowIndex);
    result.FileName{itype} = raw_tab1.FileName_raw(rowIndex);
    result.cellVolumn{itype} = raw_tab1.AreaShape_Volume(rowIndex).*voxel_unit;
    
    
    % Assuming raw_tab is your table and FileName_raw is a cell array column
    fileNames = raw_tab2.FileName_raw;

    % Use the contains function to create a logical index of rows containing 'DMSO'
    sampleIndices = contains(fileNames, types(itype));

    % Get the row indices where 'DMSO' is found
    rowIndex = find(sampleIndices);      

    tab_cluster = raw_tab2(rowIndex,:);

    imageNum = unique(tab_cell.ImageNumber);
    for iImg = imageNum'
        temp_tab_cell = tab_cell(tab_cell.ImageNumber == iImg,:);   
        nuclear_idxs = unique(temp_tab_cell.ObjectNumber);

        temp_tab_cluster = tab_cluster(tab_cluster.ImageNumber == iImg,:);

        for inuc = nuclear_idxs'                        
            select_cluster_row_idxs = find(temp_tab_cluster.Parent_Nuclei==inuc);
            if isempty(select_cluster_row_idxs)
                temp_clusterNumPerCell = 0; temp_clusterVolPerCell = 0; temp_clusterIntensityPerCell = 0;
            else
                temp_clusterNumPerCell = length(select_cluster_row_idxs);
                % temp_clusterVolPerCell = mean(temp_tab_cluster.AreaShape_Volume(select_cluster_row_idxs)).*voxel_unit;
                temp_clusterIntensityPerCell = mean(temp_tab_cluster.Intensity_IntegratedIntensity_raw(select_cluster_row_idxs));    

                temp_clusterVolPerCell = mean(temp_tab_cluster.AreaShape_Volume(select_cluster_row_idxs)).*voxel_unit;
                
            end
            clusterNumPerCell = [clusterNumPerCell;temp_clusterNumPerCell];
            clusterVolPerCell = [clusterVolPerCell;temp_clusterVolPerCell];
            clusterIntensityPerCell = [clusterIntensityPerCell;temp_clusterIntensityPerCell];  
            imageIdxOfCell = [imageIdxOfCell;iImg];
            nuclearIdxOfCell = [nuclearIdxOfCell;inuc];
        end    
    end

    result.clusterVolPerCell{itype} = clusterVolPerCell;           
    result.clusterNumPerCell{itype} = clusterNumPerCell;    
    result.clusterIntensityPerCell{itype} = clusterIntensityPerCell;
    result.imageIdxOfCell{itype} = imageIdxOfCell;
    result.nuclearIdxOfCell{itype} = nuclearIdxOfCell;
end

% Merge to a large summary table
% Preallocate empty table
merge_tab = table();

% Loop over each type (each cell in the struct fields)
for i = 1:numel(types)
    % Build a temporary table for this type
    T = table();

    % Each field in result is a cell array, so index with {i}
    T.ImageIndex             = result.imageIdxOfCell{i};
    T.NuclearIndex           = result.nuclearIdxOfCell{i};
    T.cellIntensity          = result.cellIntensity{i};
    T.cellVolumn             = result.cellVolumn{i};
    T.clusterVolPerCell      = result.clusterVolPerCell{i};
    T.clusterNumPerCell      = result.clusterNumPerCell{i};
    T.clusterIntensityPerCell= result.clusterIntensityPerCell{i};
    

    % Add a column with the type label, repeated for all rows
    T.type = repmat(types(i), height(T), 1);
    T.PathName               = result.PathName{i};
    T.FileName               = result.FileName{i};

    % Append to merged table
    merge_tab = [merge_tab; T];
end

save_path = 'C:\Users\Zuhui\Downloads\ChenFei_INTAC_temp\20251030_confocal_JF549_S5P_HaloRPB1\JF549 S5P cluster-number; cluster-intensity; total-intensity_Zuhui\result_summary';
writetable(merge_tab,fullfile(save_path,sprintf('result_summary_C561_NVP2_%s.csv',datestr(now,'yyyymmdd'))));
%% Live-SR cluster barplot: plot results
close all;
% ================== cell_intensity ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig1 = figure; hold all;
y_mean = cellfun(@mean,result.cellIntensity);
y_std = cellfun(@std,result.cellIntensity);
y_len = cellfun(@length,result.cellIntensity);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cell intensity', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.cellIntensity); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.cellIntensity)
    allData = result.cellIntensity{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8];

% ================== cell_volume ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig2 = figure; hold all;
y_mean = cellfun(@mean,result.cellVolumn);
y_std = cellfun(@std,result.cellVolumn);
y_len = cellfun(@length,result.cellVolumn);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cell volumn', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.cellVolumn); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.cellVolumn)
    allData = result.cellVolumn{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 

% ================== clusterNumPerCell ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig3 = figure; hold all;
y_mean = cellfun(@mean,result.clusterNumPerCell);
y_std = cellfun(@std,result.clusterNumPerCell);
y_len = cellfun(@length,result.clusterNumPerCell);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster # Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.clusterNumPerCell); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.clusterNumPerCell)
    allData = result.clusterNumPerCell{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end


% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 



% ================== clusterVolPerCell ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig4 = figure; hold all;
y_mean = cellfun(@mean,result.clusterVolPerCell);
y_std = cellfun(@std,result.clusterVolPerCell);
y_len = cellfun(@length,result.clusterVolPerCell);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster Volumn Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.clusterVolPerCell); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.clusterVolPerCell)
    allData = result.clusterVolPerCell{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 



% ================== clusterIntensityPerCell ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig5 = figure; hold all;
y_mean = cellfun(@mean,result.clusterIntensityPerCell);
y_std = cellfun(@std,result.clusterIntensityPerCell);
y_len = cellfun(@length,result.clusterIntensityPerCell);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster Intensity Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.clusterIntensityPerCell); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.clusterIntensityPerCell)
    allData = result.clusterIntensityPerCell{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 

% % save figure 
% save_path = 'C:\Users\Zuhui\Downloads\ChenFei_INTAC_temp\20241212_CPSF73dTAG_HaloRPB1_fixed_drugTreat_measure\20250113_results_v2';
% exportgraphics(fig1, fullfile(save_path,'Cell_Intensity.pdf'));
% exportgraphics(fig2, fullfile(save_path,'Cell_Volume.pdf'));
% exportgraphics(fig3, fullfile(save_path,'ClusterNumberPerCell.pdf'));
% exportgraphics(fig4, fullfile(save_path,'ClusterVolumnPerCell.pdf'));
% exportgraphics(fig5, fullfile(save_path,'ClusterIntensityPerCell.pdf'));


%% ======================Fixed-cell imaged in Nikon NSPARC confocal, using DAPI to select nucleus ==============================

%% Confocal cluster barplot: prepare results
close all;clear;clc;

parent_folder = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260530_SPT5短时间\results\Sauvola_thres7_low0p5';
types = ["dmso","dtag1h","dtag2h","dtag3h"];exclude_cell_idx = {[],[],[],[],[],[],[],[]};


raw_tab1 = readtable(fullfile(parent_folder,'Nuclei.csv'));
raw_tab2 = readtable(fullfile(parent_folder,'Cluster.csv'));

voxel_unit = 0.06*0.06*0.2; % unit um^3/voxel

for itype = 1:length(types)       
    clusterNumPerCell = [];
    clusterVolPerCell = [];
    clusterIntensityPerCell = [];
    imageIdxOfCell = [];
    nuclearIdxOfCell = [];    

    % Assuming raw_tab is your table and FileName_raw is a cell array column
    fileNames = raw_tab1.FileName_raw_RPB1;
    % fileNames = raw_tab1.FileName_raw;

    % Use the contains function to create a logical index of rows containing 'DMSO'
    sampleIndices = contains(fileNames, types(itype));

    % Get the row indices where 'DMSO' is found
    rowIndex = find(sampleIndices);       

    % Exclude specific indices for the current type
    if itype <= length(exclude_cell_idx) && ~isempty(exclude_cell_idx{itype})
        % Remove elements at positions specified by exclude_cell_idx{itype}
        exclude_indices = exclude_cell_idx{itype}; % Assuming these are positions in rowIndex
        rowIndex(exclude_indices) = [];
    end
    tab_cell = raw_tab1(rowIndex,:);

    result.cellIntensity{itype} = raw_tab1.Intensity_IntegratedIntensity_raw_RPB1(rowIndex);     
    % result.cellIntensity{itype} = raw_tab1.Intensity_IntegratedIntensity_raw(rowIndex); 
    % result.cellVolumn{itype} = raw_tab1.AreaShape_Volume(rowIndex).*voxel_unit;
    result.PathName{itype} = raw_tab1.PathName_raw_RPB1(rowIndex);
    result.FileName{itype} = raw_tab1.FileName_raw_RPB1(rowIndex);
    % result.PathName{itype} = raw_tab1.PathName_raw(rowIndex);
    % result.FileName{itype} = raw_tab1.FileName_raw(rowIndex);

    result.cellVolumn{itype} = raw_tab1.AreaShape_Volume(rowIndex).*voxel_unit;
    
    % Assuming raw_tab is your table and FileName_raw is a cell array column
    fileNames = raw_tab2.FileName_raw_RPB1;
    % fileNames = raw_tab2.FileName_raw;

    % Use the contains function to create a logical index of rows containing 'DMSO'
    sampleIndices = contains(fileNames, types(itype));

    % Get the row indices where 'DMSO' is found
    rowIndex = find(sampleIndices);      

    tab_cluster = raw_tab2(rowIndex,:);

    imageNum = unique(tab_cell.ImageNumber);
    for iImg = imageNum'
        temp_tab_cell = tab_cell(tab_cell.ImageNumber == iImg,:);   
        nuclear_idxs = unique(temp_tab_cell.ObjectNumber);

        temp_tab_cluster = tab_cluster(tab_cluster.ImageNumber == iImg,:);

        for inuc = nuclear_idxs'                        
            select_cluster_row_idxs = find(temp_tab_cluster.Parent_Nuclei==inuc);
            if isempty(select_cluster_row_idxs)
                temp_clusterNumPerCell = 0; temp_clusterVolPerCell = 0; temp_clusterIntensityPerCell = 0;
            else
                temp_clusterNumPerCell = length(select_cluster_row_idxs);
                temp_clusterVolPerCell = mean(temp_tab_cluster.AreaShape_Volume(select_cluster_row_idxs)).*voxel_unit;
                temp_clusterIntensityPerCell = mean(temp_tab_cluster.Intensity_IntegratedIntensity_raw_RPB1(select_cluster_row_idxs));   
                % temp_clusterIntensityPerCell = mean(temp_tab_cluster.Intensity_IntegratedIntensity_raw(select_cluster_row_idxs)); 
          
            end
            clusterNumPerCell = [clusterNumPerCell;temp_clusterNumPerCell];
            clusterVolPerCell = [clusterVolPerCell;temp_clusterVolPerCell];
            clusterIntensityPerCell = [clusterIntensityPerCell;temp_clusterIntensityPerCell];  
            imageIdxOfCell = [imageIdxOfCell;iImg];
            nuclearIdxOfCell = [nuclearIdxOfCell;inuc];
        end    
    end

    result.clusterVolPerCell{itype} = clusterVolPerCell;           
    result.clusterNumPerCell{itype} = clusterNumPerCell;    
    result.clusterIntensityPerCell{itype} = clusterIntensityPerCell;
    result.imageIdxOfCell{itype} = imageIdxOfCell;
    result.nuclearIdxOfCell{itype} = nuclearIdxOfCell;
end

% Merge to a large summary table
% Preallocate empty table
merge_tab = table();

% Loop over each type (each cell in the struct fields)
for i = 1:numel(types)
    % Build a temporary table for this type
    T = table();

    % Each field in result is a cell array, so index with {i}
    T.ImageIndex             = result.imageIdxOfCell{i};
    T.NuclearIndex           = result.nuclearIdxOfCell{i};
    T.cellIntensity          = result.cellIntensity{i};
    T.cellVolumn             = result.cellVolumn{i};
    T.clusterVolPerCell      = result.clusterVolPerCell{i};
    T.clusterNumPerCell      = result.clusterNumPerCell{i};
    T.clusterIntensityPerCell= result.clusterIntensityPerCell{i};
    

    % Add a column with the type label, repeated for all rows
    T.type = repmat(types(i), height(T), 1);
    T.PathName               = result.PathName{i};
    T.FileName               = result.FileName{i};

    % Append to merged table
    merge_tab = [merge_tab; T];
end

save_path = fullfile(parent_folder,'result_summary');
if ~exist(save_path,"dir")
    mkdir(save_path)
end
writetable(merge_tab,fullfile(save_path,sprintf('result_summary_20260530_spt5-NTD_Sauvola_thres7_low0p5_%s.csv',datestr(now,'yyyymmdd'))));

%% Confocal cluster barplot: plot results
% close all;
% ================== cell_intensity ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig1 = figure; hold all;
y_mean = cellfun(@mean,result.cellIntensity);
y_std = cellfun(@std,result.cellIntensity);
y_len = cellfun(@length,result.cellIntensity);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cell intensity', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.cellIntensity); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.cellIntensity)
    allData = result.cellIntensity{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8];

% ================== cell_volume ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig2 = figure; hold all;
y_mean = cellfun(@mean,result.cellVolumn);
y_std = cellfun(@std,result.cellVolumn);
y_len = cellfun(@length,result.cellVolumn);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cell volumn', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.cellVolumn); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.cellVolumn)
    allData = result.cellVolumn{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 

% ================== clusterNumPerCell ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig3 = figure; hold all;
y_mean = cellfun(@mean,result.clusterNumPerCell);
y_std = cellfun(@std,result.clusterNumPerCell);
y_len = cellfun(@length,result.clusterNumPerCell);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster # Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.clusterNumPerCell); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.clusterNumPerCell)
    allData = result.clusterNumPerCell{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end


% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 



% ================== clusterVolPerCell ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig4 = figure; hold all;
y_mean = cellfun(@mean,result.clusterVolPerCell);
y_std = cellfun(@std,result.clusterVolPerCell);
y_len = cellfun(@length,result.clusterVolPerCell);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster Volumn Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.clusterVolPerCell); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.clusterVolPerCell)
    allData = result.clusterVolPerCell{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 



% ================== clusterIntensityPerCell ================== %
x = categorical(types); % default is alphabetical
x = reordercats(x,types);  % change it to the original order
fig5 = figure; hold all;
y_mean = cellfun(@mean,result.clusterIntensityPerCell);
y_std = cellfun(@std,result.clusterIntensityPerCell);
y_len = cellfun(@length,result.clusterIntensityPerCell);
y_sem = y_std./sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster Intensity Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(result.clusterIntensityPerCell); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(result.clusterIntensityPerCell)
    allData = result.clusterIntensityPerCell{i}; % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 

% % save figure 
% save_path = 'C:\Users\Zuhui\Downloads\ChenFei_INTAC_temp\20241212_CPSF73dTAG_HaloRPB1_fixed_drugTreat_measure\20250113_results_v2';
% exportgraphics(fig1, fullfile(save_path,'Cell_Intensity.pdf'));
% exportgraphics(fig2, fullfile(save_path,'Cell_Volume.pdf'));
% exportgraphics(fig3, fullfile(save_path,'ClusterNumberPerCell.pdf'));
% exportgraphics(fig4, fullfile(save_path,'ClusterVolumnPerCell.pdf'));
% exportgraphics(fig5, fullfile(save_path,'ClusterIntensityPerCell.pdf'));

%%  Cluster barplot: plot results from saved merge table
% close all;
% result = readtable(fullfile(save_path,'filt_result_summary_IAAdTAG_Fixed_HaloRPB1_20260420.csv'));
% save_path = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260530_SPT5短时间\results\Sauvola_thres7\result_summary';
% result = readtable(fullfile(save_path,'result_summary_20260530_spt5-NTD_Sauvola_thres7_20260601.csv'));

save_path = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260530_SPT5短时间\results\Sauvola_thres7_low0p5\result_summary';
result = readtable(fullfile(save_path,'filter_result_summary_20260530_spt5-NTD_Sauvola_thres7_low0p5_20260602.csv'));
newOrder = ["dmso","dtag1h","dtag2h","dtag3h"];

% Convert to categorical and reorder categories
result.type = categorical(result.type);
result.type = reordercats(result.type, newOrder);

% Reorder table rows
result = sortrows(result, 'type');

% Now grouping will follow your new order
[G, typeLabels] = findgroups(result.type);
x = categorical(typeLabels); % default is alphabetical
% x = reordercats(x,typeLabels);  % change it to the original order
% ================== cell_intensity ================== %
fig1 = figure;  hold all;
y_mean = splitapply(@mean, result.cellIntensity, G);
y_std  = splitapply(@std, result.cellIntensity, G);
y_len  = splitapply(@numel, result.cellIntensity, G);
y_sem  = y_std ./ sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cell intensity', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)
% overlay data point
hold on
xCenter = 1:length(typeLabels); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(typeLabels)  
    allData = result.cellIntensity(G==i); % bound fraction
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8];

% ================== cell_volume ================== %
fig2 = figure; hold all;
y_mean = splitapply(@mean, result.cellVolumn, G);
y_std  = splitapply(@std, result.cellVolumn, G);
y_len  = splitapply(@numel, result.cellVolumn, G);
y_sem  = y_std ./ sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cell volumn', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(typeLabels); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(typeLabels)
    allData = result.cellVolumn(G==i); 
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 

% ================== clusterNumPerCell ================== %
fig3 = figure;  hold all;
y_mean = splitapply(@mean, result.clusterNumPerCell, G);
y_std  = splitapply(@std, result.clusterNumPerCell, G);
y_len  = splitapply(@numel, result.clusterNumPerCell, G);
y_sem  = y_std ./ sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster # Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(typeLabels); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(typeLabels)
    allData = result.clusterNumPerCell(G==i); 
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 



% ================== clusterVolPerCell ================== %
fig4 = figure; hold all;
y_mean = splitapply(@mean, result.clusterVolPerCell, G);
y_std  = splitapply(@std, result.clusterVolPerCell, G);
y_len  = splitapply(@numel, result.clusterVolPerCell, G);
y_sem  = y_std ./ sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster Volumn Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(typeLabels); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(typeLabels)
    allData = result.clusterVolPerCell(G==i); 
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 



% ================== clusterIntensityPerCell ================== %
fig5 = figure; hold all;
y_mean = splitapply(@mean, result.clusterIntensityPerCell, G);
y_std  = splitapply(@std, result.clusterIntensityPerCell, G);
y_len  = splitapply(@numel, result.clusterIntensityPerCell, G);
y_sem  = y_std ./ sqrt(y_len);

bar(x,y_mean,'FaceColor','none','EdgeColor','k','LineWidth',2);  % categorical(label) is the x label
ylabel('Cluster Intensity Per Cell', 'FontSize', 20); 
% overlay with error bar
errorbar(x,y_mean, y_sem, '.', 'color', 'k', 'linewidth', 1); hold off % errorbar(x,y,err)

% overlay data point
hold on
xCenter = 1:length(typeLabels); 
spread = 0.5; % 0=no spread; 0.5=random spread within box bounds (can be any value)
for i = 1:length(typeLabels)
    allData = result.clusterIntensityPerCell(G==i); 
    plot(rand(size(allData))*spread -(spread/2) + xCenter(i), allData, 'k.','MarkerSize', 5)
end

% adjust format
ax = gca; ax.FontSize = 12; ax.LineWidth = 0.5; ax.XAxis.TickLabelRotation = 45;  ax.TickLabelInterpreter = 'none';  ax.XColor = 'k'; ax.YColor = 'k';   %Relative length of each axis, specified as a three-element vector of the form [px py pz] 
ax.PlotBoxAspectRatio = [1 2 1]; % ax.YLim = [0, 0.8]; 

