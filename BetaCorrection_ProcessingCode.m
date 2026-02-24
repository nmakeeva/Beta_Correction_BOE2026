clear; clc; close all;
%%
%   Data analysis software for β-correction
%   β is calculated from static phantom
%   Corrected and uncorrected SFI values are calculated from flow phantom
%   ROIs can be selected manually or set beforehand
% Inputs:
%   RawImage_static and RawImage_flow   - 3D array of raw grayscale frames [rows x cols x frames]
% Parameters:  
%   n                - spatial averaging window size
%   ms               - camera exposure time [ms]
%   SelectROI        - 0: use provided ROI position, 1: draw ROI manually
%   roiPos           - ROI position vector [x y width height] (if SelectROI=0)
% Output:
%   ImageStorage     - struct with fields: SC, SFI, SC_ROI, SFI_ROI, Beta
%   SFI_Corrected    - corrected SFI map
% Displayed: raw flow phantom image, SFI map, and corrected SFI map

% Data loading
load RawImage_static.mat % load static phantom data
load RawImage_flow.mat % load flow phantom data

% Processed data
ProcessedFileName_Beta =  'BetaData.mat';
ProcessedFileName_SFI = 'SFIData.mat';

% Define parameters
ms = 10; % Exposure time
n = 5; % window size
roiPos_static = [500,500,400,400]; % ROI for static phantom
SelectROI_Static = 1; % 1 - ROI is drawn; 0 - ROI is preselected
SelectROI_Flow = 1; % 1 - ROI is drawn; 0 - ROI is preselected

%% GET BETA VALUES

if isfile(ProcessedFileName_Beta) % Check if the processed data exists
    load(ProcessedFileName_Beta)
else
    StaticImageStorage = BetaCorrection_ImageProcessing(RawImageStack_Static, n, ms,SelectROI_Static,roiPos_static); % Getting Beta Values
    for i = 1:numel(StaticImageStorage)
        Beta = StaticImageStorage.Beta;
    end
    %% SAVE BETA
    save(ProcessedFileName_Beta, "StaticImageStorage","Beta", '-v7.3');
end

%% FLOW PHANTOM DATA PROCESSING

if isfile(ProcessedFileName_SFI) % Check if the processed data exists
    load(ProcessedFileName_SFI)
else
    FlowImageStorage = BetaCorrection_ImageProcessing(RawImageStack_Flow, n, ms,SelectROI_Flow, roiPos_static); % Getting Flow data
    for i = 1:numel(FlowImageStorage)
        SFI = FlowImageStorage.SFI;
        SFI_Corrected = SFI.*Beta;
        SFI_ROI = FlowImageStorage.SFI_ROI;
        SFI_ROI_Corrected = SFI_ROI.*Beta;
    end
end

%% SAVE FLOW PHANTOM DATA
save(ProcessedFileName_SFI, "FlowImageStorage", "SFI","SFI_Corrected", '-v7.3');

%% DISPLAY DATA
figure
t = tiledlayout(1,3);
im1 = nexttile;
imagesc(RawImageStack_Flow(:,:,1)); axis image; colormap(im1,'gray'); clim([0 100]); title('RawImage')
im2 = nexttile;
imagesc(SFI); axis image; colormap(im2,'turbo'); clim([0 500]); colorbar; title('Speckle Flow Index, a.u.')
im3 = nexttile;
imagesc(SFI_Corrected); axis image; colormap(im3,'turbo'); clim([0 500]); colorbar; title('corrected Speckle Flow Index, a.u.')
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 14);
set(findall(gcf, '-property', 'FontWeight'), 'FontWeight', 'normal');

%% FUNCTIONS
function ImageStorage = BetaCorrection_ImageProcessing(RawImageStack, ProcessingWindow, ExposureTime, SelectROI, roiPos)
% Image Analisys of Flow and Static Phantom
% Function to compute average spatial spatial speckle contrast and speckle flow index over an ROI
% Inputs:
%   RawImageStack    - 3D array of raw grayscale frames [rows x cols x frames]
%   ProcessingWindow - spatial averaging window size
%   ExposureTime     - camera exposure time [ms]
%   SelectROI        - 0: use provided ROI position, 1: draw ROI manually
%   roiPos           - ROI position vector [x y width height] (if SelectROI=0)
% Output:
%   ImageStorage     - struct with fields: SC, SFI, SC_ROI, SFI_ROI, Beta
SC_sum = 0;
for i = 1:size(RawImageStack,3)
    rawImage = RawImageStack(:,:,i);
    [SC,SFI] = LSI_SCSFI_spatial(rawImage, ProcessingWindow, ExposureTime);
    SC_sum = SC_sum + SC;
    if i == 1
    figure(1); imagesc(SFI); axis image;
    if SelectROI == 0
        roi = drawrectangle('Position',roiPos);
    else
        roi = drawrectangle;
    end
    roi.Selected = 1;
    roi.InteractionsAllowed = 'none';
    ROImask = createMask(roi);
    end
end

SC_av(:,:) = SC_sum./i; % average SC
SFI_av(:,:) = 1./(2*ExposureTime/1000.*(SC_av(:,:).^2)); % calculate SFI from averaged SC

ImageStorage.SC = SC_av;
ImageStorage.SFI = SFI_av;
ImageStorage.SFI_ROI = mean(SFI_av(ROImask));
ImageStorage.SC_ROI = mean(SC_av(ROImask));
% Formula for Beta: Beta = K^2; K - speckle contrast
ImageStorage.Beta = (mean(SC_av(ROImask)))^2;
end

function [SC,SFI] = LSI_SCSFI_spatial(rawImage, ProcessingWindow, ExposureTime)
% Function for spatial Speckle Contrast and Speckle Flow Index calculation
% Inputs:
%   rawImage     - grayscale camera frame
%   exposureTime - camera exposure time [ms]
%   windowSize   - spatial averaging window size
% Outputs:
%   SC  - Speckle Contrast
%   SFI - Speckle Flow Index

rawImage    = double(rawImage);
ExposureTime = ExposureTime / 1000; % Exposure time in us

meanFilter   = fspecial('average', ProcessingWindow);
stdImage     = stdfilt(rawImage, ones(ProcessingWindow, 'single'));
meanImage    = imfilter(rawImage, meanFilter, 'symmetric');

SC  = stdImage ./ (meanImage + 1e-10); % Speckle Contrast
SFI = 1 / (2 * ExposureTime) ./ (SC.^2 + 1e-10); % Speckle Flow Index
end