%% 3D nMDP colocalization and segmented-cluster overlap
% Calculates nMDP and Icorr from paired C561/C638 single-cell z-stacks.
% Cluster label stacks are treated as binary foreground masks using > 0.

clear; clc;

%% ---------------- USER SETTINGS ----------------
inputRoot = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260525_共定位统计\共定位统计_上传\8N_S5P_JF549\aligned_cropped_clusters_per_cell';

rawImageDir = fullfile(inputRoot, 'cell_images');
labelDir    = fullfile(inputRoot, 'cluster_labels');
outputDir   = fullfile(inputRoot, 'nMDP_colocalization_results');

channelA = 'C561'; % fix A as 561
channelB = 'C638';

saveColorNMDPStacks = true;
saveProjectionPNGs  = true;
nMDPDisplayLimit = 0.5; % Map -0.5 to blue, 0 to white, and +0.5 to red.
%% ------------------------------------------------

if ~exist(rawImageDir, 'dir')
    error('Raw image folder does not exist: %s', rawImageDir);
end
if ~exist(labelDir, 'dir')
    error('Cluster label folder does not exist: %s', labelDir);
end
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

mapDir = fullfile(outputDir, 'nMDP_maps');
if saveColorNMDPStacks || saveProjectionPNGs
    if ~exist(mapDir, 'dir')
        mkdir(mapDir);
    end
end

filesA = dir(fullfile(rawImageDir, [channelA, '_*.tif*']));
if isempty(filesA)
    error('No %s raw image files found in: %s', channelA, rawImageDir);
end

rows = cell(numel(filesA), 1);
rowCount = 0;

for k = 1:numel(filesA)
    fileA = filesA(k).name;
    fileB = replaceChannelPrefix(fileA, channelA, channelB);

    rawPathA   = fullfile(rawImageDir, fileA);
    rawPathB   = fullfile(rawImageDir, fileB);
    labelPathA = fullfile(labelDir, fileA);
    labelPathB = fullfile(labelDir, fileB);

    row = initResultRow(fileA, fileB, rawPathA, rawPathB, labelPathA, labelPathB);

    if ~exist(rawPathB, 'file')
        row.Status = "Skipped";
        row.Warning = "Missing paired raw image for channel B";
        rows{rowCount + 1} = row;
        rowCount = rowCount + 1;
        continue;
    end
    if ~exist(labelPathA, 'file') || ~exist(labelPathB, 'file')
        row.Status = "Skipped";
        row.Warning = "Missing one or both cluster label stacks";
        rows{rowCount + 1} = row;
        rowCount = rowCount + 1;
        continue;
    end

    try
        Ia = readTiffStackAsDouble(rawPathA);
        Ib = readTiffStackAsDouble(rawPathB);
        labelA = readTiffStackAsDouble(labelPathA);
        labelB = readTiffStackAsDouble(labelPathB);

        row.SizeY = size(Ia, 1);
        row.SizeX = size(Ia, 2);
        row.SizeZ = size(Ia, 3);

        if ~isequal(size(Ia), size(Ib), size(labelA), size(labelB))
            row.Status = "Skipped";
            row.Warning = sprintf('Stack size mismatch: Ia=%s, Ib=%s, labelA=%s, labelB=%s', ...
                mat2str(size(Ia)), mat2str(size(Ib)), mat2str(size(labelA)), mat2str(size(labelB)));
            rows{rowCount + 1} = row;
            rowCount = rowCount + 1;
            continue;
        end

        maskA = labelA > 0;
        maskB = labelB > 0;
        roi = maskA | maskB;

        row.ChannelAClusterVoxels = nnz(maskA);
        row.ChannelBClusterVoxels = nnz(maskB);
        row.ROI_Voxels = nnz(roi);
        row.OverlapVoxels = nnz(maskA & maskB);

        row.ChannelAOverlapPct = safePercent(row.OverlapVoxels, row.ChannelAClusterVoxels);
        row.ChannelBOverlapPct = safePercent(row.OverlapVoxels, row.ChannelBClusterVoxels);
        row.JaccardPct = safePercent(row.OverlapVoxels, row.ROI_Voxels);

        if row.ROI_Voxels == 0
            row.Status = "NoROI";
            row.Warning = "Both channel cluster masks are empty";
            nMDP = nan(size(Ia));
        else
            IaRoi = Ia(roi);
            IbRoi = Ib(roi);

            row.ChannelA_ROI_Mean = mean(IaRoi);
            row.ChannelB_ROI_Mean = mean(IbRoi);
            row.ChannelA_ROI_Max = max(IaRoi);
            row.ChannelB_ROI_Max = max(IbRoi);

            % row.ChannelA_ROI_Mean = mean(Ia,'all');
            % row.ChannelB_ROI_Mean = mean(Ib,'all');
            % row.ChannelA_ROI_Max = max(Ia,[],'all');
            % row.ChannelB_ROI_Max = max(Ib,[],'all');            

            denomA = row.ChannelA_ROI_Max - row.ChannelA_ROI_Mean;
            denomB = row.ChannelB_ROI_Max - row.ChannelB_ROI_Mean;
            denom = denomA * denomB;

            if denom == 0
                row.Status = "NoDynamicRange";
                row.Warning = "At least one channel has max equal to mean inside ROI";
                nMDP = nan(size(Ia));
            else
                nMDP = nan(size(Ia));
                nMDP(roi) = ((Ia(roi) - row.ChannelA_ROI_Mean) .* ...
                             (Ib(roi) - row.ChannelB_ROI_Mean)) ./ denom;

                row.Icorr = nnz(nMDP(roi) > 0) / row.ROI_Voxels;
                row.NMDP_Mean = mean(nMDP(roi), 'omitnan');
                row.NMDP_Median = median(nMDP(roi), 'omitnan');
                row.NMDP_Min = min(nMDP(roi), [], 'omitnan');
                row.NMDP_Max = max(nMDP(roi), [], 'omitnan');
                row.Status = "OK";
            end
        end

        [~, sampleName] = fileparts(fileA);
        if saveColorNMDPStacks
            outTif = fullfile(mapDir, [sampleName, '_nMDP_color.tif']);
            writeNMDPColorStack(nMDP, roi, outTif, nMDPDisplayLimit);
            row.NMDPColorStack = string(outTif);
        end
        if saveProjectionPNGs
            outPng = fullfile(mapDir, [sampleName, '_nMDP_maxAbsProjection.png']);
            writeNMDPProjectionPreview(nMDP, roi, outPng, nMDPDisplayLimit);
            row.NMDPProjectionPNG = string(outPng);
        end

    catch ME
        row.Status = "Error";
        row.Warning = string(ME.message);
    end

    rows{rowCount + 1} = row;
    rowCount = rowCount + 1;

    fprintf('[%d/%d] %s -> %s\n', k, numel(filesA), fileA, row.Status);
end

rows = rows(1:rowCount);
T = struct2table([rows{:}]);

outCsv = fullfile(outputDir, 'nMDP_cluster_colocalization_results.csv');
writetable(T, outCsv);

fprintf('\nProcessed %d candidate %s stacks.\n', rowCount, channelA);
fprintf('Results CSV: %s\n', outCsv);
fprintf('Map folder:  %s\n', mapDir);

%% ---------------- LOCAL FUNCTIONS ----------------
function row = initResultRow(fileA, fileB, rawPathA, rawPathB, labelPathA, labelPathB)
    row = struct();
    [~, sampleName] = fileparts(fileA);
    row.SampleName = string(sampleName);
    row.ChannelAFile = string(fileA);
    row.ChannelBFile = string(fileB);
    row.ChannelARawPath = string(rawPathA);
    row.ChannelBRawPath = string(rawPathB);
    row.ChannelALabelPath = string(labelPathA);
    row.ChannelBLabelPath = string(labelPathB);
    row.SizeY = NaN;
    row.SizeX = NaN;
    row.SizeZ = NaN;
    row.ChannelAClusterVoxels = NaN;
    row.ChannelBClusterVoxels = NaN;
    row.ROI_Voxels = NaN;
    row.OverlapVoxels = NaN;
    row.ChannelAOverlapPct = NaN;
    row.ChannelBOverlapPct = NaN;
    row.JaccardPct = NaN;
    row.ChannelA_ROI_Mean = NaN;
    row.ChannelB_ROI_Mean = NaN;
    row.ChannelA_ROI_Max = NaN;
    row.ChannelB_ROI_Max = NaN;
    row.Icorr = NaN;
    row.NMDP_Mean = NaN;
    row.NMDP_Median = NaN;
    row.NMDP_Min = NaN;
    row.NMDP_Max = NaN;
    row.NMDPColorStack = "";
    row.NMDPProjectionPNG = "";
    row.Status = "Pending";
    row.Warning = "";
end

function fileB = replaceChannelPrefix(fileA, channelA, channelB)
    prefixA = [channelA, '_'];
    prefixB = [channelB, '_'];
    if startsWith(fileA, prefixA)
        fileB = [prefixB, fileA((numel(prefixA) + 1):end)];
    else
        fileB = strrep(fileA, channelA, channelB);
    end
end

function stack = readTiffStackAsDouble(filename)
    info = imfinfo(filename);
    if isempty(info)
        error('No TIFF pages found: %s', filename);
    end

    firstPlane = imread(filename, 1, 'Info', info);
    stack = zeros(size(firstPlane, 1), size(firstPlane, 2), numel(info), 'double');
    stack(:, :, 1) = double(firstPlane);

    for z = 2:numel(info)
        stack(:, :, z) = double(imread(filename, z, 'Info', info));
    end
end

function pct = safePercent(numer, denom)
    if denom == 0
        pct = NaN;
    else
        pct = 100 * numer / denom;
    end
end

function writeNMDPColorStack(nMDP, roi, outPath, displayLimit)
    if exist(outPath, 'file')
        delete(outPath);
    end

    cmap = makeRedWhiteBlueColormap(256);
    for z = 1:size(nMDP, 3)
        rgb = nMDPSliceToRGB(nMDP(:, :, z), roi(:, :, z), displayLimit, cmap);
        if z == 1
            imwrite(rgb, outPath, 'tif', 'Compression', 'none');
        else
            imwrite(rgb, outPath, 'tif', 'WriteMode', 'append', 'Compression', 'none');
        end
    end
end

function writeNMDPProjectionPreview(nMDP, roi, outPath, displayLimit)
    projection = nan(size(nMDP, 1), size(nMDP, 2));
    projectionRoi = any(roi, 3);

    for y = 1:size(nMDP, 1)
        for x = 1:size(nMDP, 2)
            values = squeeze(nMDP(y, x, :));
            valid = ~isnan(values);
            if any(valid)
                validValues = values(valid);
                [~, idx] = max(abs(validValues));
                projection(y, x) = validValues(idx);
            end
        end
    end

    cmap = makeRedWhiteBlueColormap(256);
    rgb = nMDPSliceToRGB(projection, projectionRoi, displayLimit, cmap);
    imwrite(rgb, outPath, 'png');
end

function cmap = makeRedWhiteBlueColormap(nColors)
    if exist('customcolormap', 'file') == 2
        try
            cmap = customcolormap([0, 0.5, 1], {'#ff0000', '#ffffff', '#0000ff'}, nColors);
        catch
            cmap = customcolormap([0, 0.5, 1], {'#ff0000', '#ffffff', '#0000ff'});
        end
        if size(cmap, 1) ~= nColors
            xOld = linspace(0, 1, size(cmap, 1));
            xNew = linspace(0, 1, nColors);
            cmap = interp1(xOld, cmap, xNew, 'linear');
        end
    else
        halfN = ceil(nColors / 2);
        blueToWhite = [linspace(0, 1, halfN)', linspace(0, 1, halfN)', ones(halfN, 1)];
        whiteToRed = [ones(nColors - halfN, 1), linspace(1, 0, nColors - halfN)', linspace(1, 0, nColors - halfN)'];
        cmap = [blueToWhite; whiteToRed];
    end
end

function rgb = nMDPSliceToRGB(nMDPSlice, roiSlice, displayLimit, cmap)
    rgb = zeros([size(nMDPSlice), 3], 'uint8');
    valid = roiSlice & ~isnan(nMDPSlice);

    values = max(min(nMDPSlice, displayLimit), -displayLimit);
    scaled = (values + displayLimit) ./ (2 * displayLimit);
    indices = round(1 + scaled * (size(cmap, 1) - 1));
    indices = max(min(indices, size(cmap, 1)), 1);

    red = zeros(size(values));
    green = zeros(size(values));
    blue = zeros(size(values));

    red(valid) = cmap(indices(valid), 1);
    green(valid) = cmap(indices(valid), 2);
    blue(valid) = cmap(indices(valid), 3);

    % Keep outside-ROI and NaN pixels black.
    rgb(:, :, 1) = uint8(round(255 * red));
    rgb(:, :, 2) = uint8(round(255 * green));
    rgb(:, :, 3) = uint8(round(255 * blue));
end
