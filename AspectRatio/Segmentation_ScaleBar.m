
%% TIBD Automated Batch Processing - Cell-Level Six Group Analysis
clear; clc; close all;

% ------------------ Step 1: Configuration ------------------

%mainFolder = '/Users/hilmerdiaz/PycharmProjects/Cell_Morphology/AspectRatio/BioRep1_Double_03_24_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/2026_04_09_10_38_48--BioRep2_Double_Cells_04_09_2026_Final';
%mainFolder = '/Users/alexandravega/PycharmProjects/ApectRatio/Cell_Morphology/BioRep5_07_13_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep5_07_13_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep4_May_June_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep1_Double_No_Circularity';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep4_May_June_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep5_07_13_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/Bio1_March_2026';
%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/2026_04_09_10_38_48--BioRep2_Double_Cells_04_09_2026_Final';
mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep3_04_26_2026';

%mainFolder = '/Users/alexandravega/PycharmProjects/Cell_Morphology/AspectRatio/BioRep5_07_13_2026';


%metadataFile = fullfile(mainFolder, 'SampleID.xlsx');
%metadataFile = fullfile(mainFolder, 'ID_Samples_BioRep2_Double.xlsx');
metadataFile = fullfile(mainFolder, 'SampleID.xlsx');

if ~exist(metadataFile, 'file')
    error('Metadata file not found: %s', metadataFile);
end

metaData = readtable(metadataFile);

requiredColumns = {'Samples', 'Condition', 'CellLine'};
if ~all(ismember(requiredColumns, metaData.Properties.VariableNames))
    error('Metadata file must contain columns: Samples, Condition, CellLine');
end

% ------------------ Step 2: Initialize Cellpose ------------------

cp = cellpose(model = "cyto2");
allCellData = table();

fprintf('Metadata loaded! Starting cell-level analysis for %d samples...\n', height(metaData));

% ------------------ Step 3: Process Images ------------------

for i = 1:height(metaData)

    sampleID = metaData.Samples(i);
    currentCond = strtrim(string(metaData.Condition{i}));
    currentLine = strtrim(string(metaData.CellLine{i}));

    for m = 1:5

        fileName = sprintf('%d_%d.tif', sampleID, m);
        fullPath = fullfile(mainFolder, fileName);

        if ~exist(fullPath, 'file')
            fprintf('File not found, skipping: %s\n', fileName);
            continue;
        end

        fprintf('Processing: %s [%s | %s]\n', fileName, currentCond, currentLine);

        imgRaw = imread(fullPath);
        img = mean(single(imgRaw), 3);

        imgNorm = img ./ max(img(:));
        img_adj = adapthisteq(imgNorm);

        allLabels = segmentCells2D(cp, img_adj, ImageCellDiameter = 40);

        props = regionprops(allLabels, img, ...
            'Area', 'MajorAxisLength', 'MinorAxisLength');

        if isempty(props)
            fprintf('No cells detected in: %s\n', fileName);
            continue;
        end

        tempTable = table();

        for k = 1:length(props)

            if props(k).MinorAxisLength == 0
                aspectRatio = NaN;
            else
                aspectRatio = props(k).MajorAxisLength / props(k).MinorAxisLength;
            end

            newRow = table( ...
                sampleID, ...
                {currentCond}, ...
                {currentLine}, ...
                m, ...
                k, ...
                aspectRatio, ...
                props(k).Area, ...
                'VariableNames', {'Sample', 'Condition', 'CellLine', ...
                                  'FOV', 'CellID', 'AspectRatio', ...
                                  'Area'} ...
            );

            tempTable = [tempTable; newRow];

        end

        allCellData = [allCellData; tempTable];

        % ------------------ Visualization: Overlay on Image ------------------
        % Every cell identified by Cellpose is outlined in green.
        % Boundaries are thickened using imdilate for solid, visible outlines.

        % Convert grayscale to uint8 RGB base image
        imgDisp = uint8(imgNorm * 255);
        imgRGB  = cat(3, imgDisp, imgDisp, imgDisp);

        % Build a single binary boundary mask for ALL labeled cells,
        % then dilate it to make lines thick and solid.
        boundaryMask = false(size(allLabels));
        allIDs = unique(allLabels(:));
        allIDs = allIDs(allIDs > 0);   % remove background

        for k = allIDs'
            cellMask = (allLabels == k);

            % Erode the cell mask and XOR to get the boundary ring
            erodedMask = imerode(cellMask, strel('disk', 1));
            boundaryMask = boundaryMask | (cellMask & ~erodedMask);
        end

        % Dilate boundary mask to get thick, solid lines
        se = strel('disk', 2);
        thickBoundary = imdilate(boundaryMask, se);

        % Paint thick green boundary onto the RGB image
        imgRGB(:,:,1) = imgRGB(:,:,1) .* uint8(~thickBoundary);
        imgRGB(:,:,2) = imgRGB(:,:,2) .* uint8(~thickBoundary) + uint8(thickBoundary) * 220;
        imgRGB(:,:,3) = imgRGB(:,:,3) .* uint8(~thickBoundary);

        % -----------------------------------------------------
        % Create Overlay Figure
        % -----------------------------------------------------

        hFig = figure('Color', 'w', 'Visible', 'off');
        imshow(imgRGB);
        hold on;

        t = title(sprintf('Green: Detected cells - %d_%d.tif', sampleID, m), ...
              'FontWeight', 'bold', 'FontName', 'Monospaced');
        t.Color = [0 0 0];

        % -----------------------------------------------------
        % Calibrated Scale Bar
        % -----------------------------------------------------
        % Microscope objective: 20x
        % Calibration: 0.535 micrometers per pixel

        micronsPerPixel = 0.535;

        % -----------------------------------------------------
        % Original Image Dimensions
        % -----------------------------------------------------

        [imageHeight, imageWidth, ~] = size(imgRGB);

        % -----------------------------------------------------
        % Calculate Physical Field of View
        % -----------------------------------------------------

        fieldWidthMicrons = ...
            imageWidth * micronsPerPixel;

        fieldHeightMicrons = ...
            imageHeight * micronsPerPixel;

        % -----------------------------------------------------
        % Automatically Select Scale-Bar Length
        % -----------------------------------------------------
        % Target approximately 15% of image width.

        targetScaleBarMicrons = ...
            0.15 * fieldWidthMicrons;

        niceValues = ...
            [1 2 5 10 20 25 50 100 200 250 500 1000 2000];

        possibleValues = ...
            niceValues(niceValues <= targetScaleBarMicrons);

        if isempty(possibleValues)

            scaleBarMicrons = niceValues(1);

        else

            scaleBarMicrons = possibleValues(end);

        end

        % -----------------------------------------------------
        % Convert Scale-Bar Length to Pixels
        % -----------------------------------------------------

        scaleBarPixels = ...
            scaleBarMicrons / micronsPerPixel;

        % -----------------------------------------------------
        % Scale-Bar Position
        % -----------------------------------------------------
        % Position relative to original image dimensions.

        marginRight = round(imageWidth * 0.05);
        marginBottom = round(imageHeight * 0.08);

        x2 = imageWidth - marginRight;
        x1 = x2 - scaleBarPixels;

        y = imageHeight - marginBottom;

        % -----------------------------------------------------
        % Tick Height and Label Position
        % -----------------------------------------------------

        tickHeight = round(imageHeight * 0.012);

        labelOffset = round(imageHeight * 0.035);

        % -----------------------------------------------------
        % Draw Horizontal Scale Bar
        % -----------------------------------------------------

        line([x1 x2], [y y], ...
            'Color', 'k', ...
            'LineWidth', 4);

        % -----------------------------------------------------
        % Draw Left Vertical Tick
        % -----------------------------------------------------

        line([x1 x1], ...
            [y-tickHeight y+tickHeight], ...
            'Color', 'k', ...
            'LineWidth', 3);

        % -----------------------------------------------------
        % Draw Right Vertical Tick
        % -----------------------------------------------------

        line([x2 x2], ...
            [y-tickHeight y+tickHeight], ...
            'Color', 'k', ...
            'LineWidth', 3);

        % -----------------------------------------------------
        % Add Scale-Bar Label
        % -----------------------------------------------------

        text((x1+x2)/2, ...
            y-labelOffset, ...
            sprintf('%g \\mum', scaleBarMicrons), ...
            'Color', 'k', ...
            'FontSize', 16, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom');

        axis image;
        axis off;

        % -----------------------------------------------------
        % Save Annotated PNG Image
        % -----------------------------------------------------

        overlayName = sprintf('%d_%d_overlay.png', sampleID, m);
        overlayPath = fullfile(mainFolder, overlayName);

        exportgraphics(hFig, overlayPath, 'Resolution', 150);
        close(hFig);

        % -----------------------------------------------------
        % Display Image and Calibration Information
        % -----------------------------------------------------

        fprintf('  Overlay saved: %s\n', overlayName);

        fprintf('  Image size: %d x %d pixels\n', ...
            imageWidth, imageHeight);

        fprintf('  Calibration: %.6f um/pixel\n', ...
            micronsPerPixel);

        fprintf('  Field of view: %.2f x %.2f um\n', ...
            fieldWidthMicrons, fieldHeightMicrons);

        fprintf('  Selected scale bar: %g um\n', ...
            scaleBarMicrons);

        fprintf('  Scale bar length: %.2f pixels\n', ...
            scaleBarPixels);

    end
end

% ------------------ Step 4: Save Cell-Level Data ------------------

if isempty(allCellData)
    error('No cells were detected by Cellpose.');
end

allCellData.Condition = categorical(strtrim(string(allCellData.Condition)));
allCellData.CellLine  = categorical(strtrim(string(allCellData.CellLine)));

allCellData.Group = strcat(string(allCellData.CellLine), "-", string(allCellData.Condition));
allCellData.Group = categorical(allCellData.Group);

disp('Groups found in the data:');
disp(categories(allCellData.Group));

groupOrder = [ ...
    "Bone Clone-TC", ...
    "Bone Clone-Random", ...
    "Bone Clone-Aligned", ...
    "Parental-TC", ...
    "Parental-Random", ...
    "Parental-Aligned" ...
];

existingGroups = string(categories(allCellData.Group));
validGroupOrder = groupOrder(ismember(groupOrder, existingGroups));

missingGroups = groupOrder(~ismember(groupOrder, existingGroups));

if ~isempty(missingGroups)
    disp('Warning: These expected groups were NOT found in your data:');
    disp(missingGroups');
end

allCellData.Group = reordercats(allCellData.Group, validGroupOrder);

% Save to Excel (primary output)
excelFileName = fullfile(mainFolder, 'BioRep_CellData.xlsx');
writetable(allCellData, excelFileName);

fprintf('Success! Data saved to Excel for Python analysis.\n');

fprintf('\nAnalysis complete.\n');
fprintf('  Excel file : %s\n', excelFileName);
fprintf('  Overlays   : saved alongside each source .tif in:\n%s\n', mainFolder);
