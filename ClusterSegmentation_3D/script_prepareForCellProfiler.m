close all;clc;clear;
addpath(genpath('C:\Users\Zuhui\OneDrive - Peking University\Documents\MATLAB\bfmatlab'),'-end');

%% Split multi-channel image stacks for CellProfiler input
root_dir = 'E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260530_SPT5短时间';
raw_img_dir = fullfile(root_dir, 'raw');
save_img_dir = fullfile(root_dir,'processed_tiff');
if ~exist(save_img_dir,"dir")
    mkdir(save_img_dir)    
end

img_list = dir(fullfile(raw_img_dir,'*.nd2'));
name_pat = "SPT5";
channel = 1;  total_channel_number = 2; channel_name = 'C405';
temp_Filenames = {img_list.name}; idx = contains(temp_Filenames,name_pat);
img_list = img_list(idx);
for i = 1:length(img_list)    

    now_img = bfopen(fullfile(img_list(i).folder,img_list(i).name));

    imgstack_560 = now_img{1}(channel:total_channel_number:length(now_img{1}),1);    

    fprintf('Converting image: %s ... %d/%d \n',img_list(i).name, i,length(img_list));

    img_name = sprintf('%s_%s.tif',img_list(i).name(1:end-4),channel_name);
    WriteTiffStack(save_img_dir,img_name,imgstack_560)
    fprintf('Saved file %d/%d for channel %s...\n',i,length(img_list),channel_name);

end

img_list = dir(fullfile(raw_img_dir,'*.nd2'));
name_pat = "SPT5";
channel = 2;  total_channel_number = 2; channel_name = 'C488';
temp_Filenames = {img_list.name}; idx = contains(temp_Filenames,name_pat);
img_list = img_list(idx);
for i = 1:length(img_list)    

    now_img = bfopen(fullfile(img_list(i).folder,img_list(i).name));

    imgstack_560 = now_img{1}(channel:total_channel_number:length(now_img{1}),1);    

    fprintf('Converting image: %s ... %d/%d \n',img_list(i).name, i,length(img_list));

    img_name = sprintf('%s_%s.tif',img_list(i).name(1:end-4),channel_name);
    WriteTiffStack(save_img_dir,img_name,imgstack_560)
    fprintf('Saved file %d/%d for channel %s...\n',i,length(img_list),channel_name);

end

%% Auxiliary Function
function WriteTiffStack(img_dir,img_name,MOVING_RegisteredImage)
% WriteTiffStack Append a blank zero-value frame at the first and last
% frame and save into TIFF stack.

% Define the output file name for the TIFF stack
% outputFileName = 'output_stack_with_zeros.tiff';
outputFileName = fullfile(img_dir,img_name);

% Create a blank zero value frame
blankFrame = zeros(size(MOVING_RegisteredImage{1}), 'uint16');

% Insert the blank frame at the beginning and the end of the image stack
MOVING_RegisteredImage = [{blankFrame}; MOVING_RegisteredImage; {blankFrame}];

% Create a TIFF object for writing the stack
t = Tiff(outputFileName, 'w');

% Loop through the updated cell array and write each image to the TIFF stack
for i = 1:length(MOVING_RegisteredImage)
    currentImage = MOVING_RegisteredImage{i};
    
    % Write the image to the TIFF stack
    tagstruct.ImageLength = size(currentImage, 1);
    tagstruct.ImageWidth = size(currentImage, 2);
    tagstruct.Photometric = Tiff.Photometric.MinIsBlack;
    tagstruct.BitsPerSample = 16;
    tagstruct.SamplesPerPixel = 1;
    tagstruct.RowsPerStrip = size(currentImage, 1);
    tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
    t.setTag(tagstruct);
    
    t.write(currentImage);
    
    % Write the directory information for the current image
    if i < length(MOVING_RegisteredImage)
        t.writeDirectory();
    end
end

% Close the TIFF object
t.close();
end
