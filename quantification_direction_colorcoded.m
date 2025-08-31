clear; clc;

%% USER SETTINGS -----------------------------------------------------------
current_sequence = 'sequence0605';
output_folder    = 'sequence0605_output';
video_name       = 'direction_video';
csv_filename     = 'direction_results.csv';   % inside output_folder
fps              = 5;
use_parallel     = true;

% Crop window -------------------------------------------------------------
crop_rows = 1000;
crop_cols = 1000;     % must exceed colour-bar + labels width

% Overlay / colour-bar params ---------------------------------------------
interval_text = 'Time interval: 1.5 min';
font_size     = 20;
font_color    = [255 255 255];
colorbar_w    = 40;          % px
num_ticks     = 5;           % ticks for [-1..1]
label_offset  = 5;           % px left of bar
cmin          = -1.0;        % clamp range for cos similarity
cmax          =  1.0;
% -------------------------------------------------------------------------

%% Resolve paths -----------------------------------------------------------
maskFile   = fullfile(current_sequence,'mask000.tif');
csvFile    = fullfile(output_folder,csv_filename);
frames_dir = fullfile(output_folder,"tmp_folder");

if ~isfile(maskFile), error('Mask file "%s" missing',maskFile); end
if ~isfile(csvFile ), error('CSV "%s" missing',csvFile ); end
if ~exist(frames_dir,'dir'), mkdir(frames_dir); end

%% Load mask volume & crop limits -----------------------------------------
maskVol = readTiffStack(maskFile);
[H,W,Z] = size(maskVol);
crop_rows = min(crop_rows,H);
crop_cols = min(crop_cols,W);
assert(crop_cols > colorbar_w + label_offset + 30, ...
    'Increase crop_cols to fit the internal colorbar and labels');
fprintf('Volume %d×%d×%d  →  Crop %d×%d\n',H,W,Z,crop_rows,crop_cols);

%% Pre-compute label pixel indices (MIP silhouette for each label) --------
labels = unique(maskVol(:)); labels(labels==0) = []; nLab = numel(labels);
labelIdx = cell(nLab,1);
for k = 1:nLab
    % 2D silhouette of this label across Z (any voxel along Z)
    slice2d = any(maskVol==labels(k),3);
    % Crop to requested region (top-left crop)
    labelIdx{k} = find(slice2d(1:crop_rows, 1:crop_cols));
end

%% Read DIRECTIONS CSV (wide) ---------------------------------------------
T = readtable(csvFile, 'VariableNamingRule','preserve');

% Expect a 'frame' column and many 'c_###' columns
if ~ismember('frame', T.Properties.VariableNames)
    error('CSV must contain a "frame" column');
end

% Extract mapping: label number -> cosine series (double row vector)
allVarNames = T.Properties.VariableNames;
cosMap = containers.Map();   % key: 'x###'  value: double array (per frame)

% Frames (assumed 1..N, but we’ll respect what is there)
frames = T.frame;
if ~isnumeric(frames), frames = table2array(frames); end
frames = frames(:);
max_time = frames(end);

% Build map for each 'c_XXX' column (apply smoothing + NaN rules)
win = 5;  % 5-neighbour (window length = 5)
cosMap = containers.Map();   % key: 'x###'  value: processed series (row vec)

for v = 1:numel(allVarNames)
    vn = allVarNames{v};
    if startsWith(vn,'c_','IgnoreCase',true)
        tok = regexp(vn,'\d+','match');
        if isempty(tok), continue; end
        labNum = str2double(tok{1});
        key = ['x' num2str(labNum)];

        arr = T.(vn);
        arr = double(arr(:))';  % row vector

        % --- NEW: preprocess ---
        arr_proc = preprocess_series_with_nan_rules(arr, win);

        cosMap(key) = arr_proc;
    end
end

% Report how many c_### columns were found
fprintf('# direction columns found: %d\n', cosMap.Count);

% Diverging colormap Blue→White→Red (256×3, double in [0,1])
cmap = bwr_256();

%% Build linear colour bar for [-1..1] ------------------------------------
clrbar = zeros(crop_rows, colorbar_w, 3, 'uint8');
for r = 1:crop_rows
    % nv: 0..1 from bottom(-1, blue) to top(+1, red); invert for top→bottom draw
    % We want top=+1 (red), bottom=-1 (blue)
    frac = 1 - (r-0.5)/crop_rows;     % 0..1, top to bottom
    val  = cmin + frac*(cmax-cmin);   % linear in [-1..1]
    idx  = val_to_cmap_index(val, cmin, cmax, size(cmap,1));
    clr  = uint8(round(255*cmap(idx,:)));
    clrbar(r,:,1) = clr(1);
    clrbar(r,:,2) = clr(2);
    clrbar(r,:,3) = clr(3);
end

% Tick labels and positions (linear space)
tick_vals = linspace(cmin, cmax, num_ticks);  % e.g., [-1 -0.5 0 0.5 1]
row_pos   = round( (1 - (tick_vals - cmin)./(cmax - cmin)) * crop_rows );
row_pos   = max(min(row_pos, crop_rows - font_size), 1);   % keep on-screen

%% Parallel setup ----------------------------------------------------------
parArg = 0;
if use_parallel && license('test','Distrib_Computing_Toolbox')
    if isempty(gcp('nocreate')), parpool; end, parArg = Inf;
end

%% Render frames -----------------------------------------------------------
fprintf('Rendering %d frames …\n', max_time);
parfor (t = 1:max_time, parArg)
    % RGB buffers as flat vectors for speed
    Npix = crop_rows*crop_cols;
    R = zeros(Npix,1,'single');
    G = zeros(Npix,1,'single');
    B = zeros(Npix,1,'single');

    % Paint each label region with its color at frame t
    for kLab = 1:nLab
        lbl  = labels(kLab);
        key  = ['x' num2str(lbl)];
        val  = NaN;
        if isKey(cosMap, key)
            arr = cosMap(key);
            if t <= numel(arr), val = arr(t); end
        end

        % Map val in [-1,1] to colour; NaN -> black

        if ~isnan(val)
            idx = val_to_cmap_index(val, cmin, cmax, size(cmap,1));
            clr = cmap(idx,:);
        else
            clr = [0 0 0];  % black
        end

        pix = labelIdx{kLab};
        % Take max to combine overlapping labels (shouldn’t overlap, but safe)
        R(pix) = max(R(pix), clr(1));
        G(pix) = max(G(pix), clr(2));
        B(pix) = max(B(pix), clr(3));
    end

    % Assemble RGB image
    rgb = cat(3, reshape(R,[crop_rows crop_cols]), ...
                 reshape(G,[crop_rows crop_cols]), ...
                 reshape(B,[crop_rows crop_cols]));
    rgb = uint8(round(rgb*255));

    % Insert colour bar (right edge)
    rgb(:, crop_cols-colorbar_w+1:crop_cols, :) = clrbar;

    % Insert tick labels (left of bar)
    frameImg = rgb;
    x_lbl = crop_cols - colorbar_w - label_offset;
    y_offset = round(font_size * 0.6);
    for j = 1:num_ticks
        lbltxt = sprintf('%+.1f', tick_vals(j));
        frameImg = insertText(frameImg, [x_lbl row_pos(j)+y_offset], lbltxt, ...
            'FontSize', font_size, 'TextColor', font_color, ...
            'BoxOpacity', 0, 'AnchorPoint','RightCenter');
    end

    % Interval text
    frameImg = insertText(frameImg, [5 5], interval_text, ...
        'FontSize', font_size, 'TextColor', font_color, ...
        'BoxOpacity', 0, 'AnchorPoint', 'LeftTop');

    imwrite(frameImg, fullfile(frames_dir, sprintf('frame_%04d.png', t)));
end
fprintf('Frames written to %s\n', frames_dir);

function_img_to_video(frames_dir, 'frame_*.png', video_name, 30, 'mp4', true);
fprintf('Final video saved');

%% ----------------------- Helper functions --------------------------------
function vol = readTiffStack(fname)
    info = imfinfo(fname);
    N = numel(info);
    vol = zeros(info(1).Height, info(1).Width, N, 'uint16');
    for k = 1:N
        vol(:,:,k) = imread(fname, k);
    end
end

function idx = val_to_cmap_index(val, vmin, vmax, nColors)
    % Clamp to [vmin, vmax], map to [1..nColors]
    if isnan(val)
        idx = nColors; return;
    end
    if vmin == vmax
        idx = ceil(nColors/2);
        return;
    end
    val = max(min(val, vmax), vmin);
    frac = (val - vmin) / (vmax - vmin);   % 0..1
    idx = min(max(round(frac*(nColors-1)) + 1, 1), nColors);
end

function cmap = bwr_256()
    % Simple Blue–White–Red diverging colormap (256×3)
    n = 256;
    half = n/2;
    % Blue->White
    b2w = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1)];
    % White->Red
    w2r = [ones(half,1), linspace(1,0,half)', linspace(1,0,half)'];
    cmap = [b2w; w2r];
    % Ensure exactly 256
    if size(cmap,1) ~= n
        cmap = imresize(cmap, [n 3], 'nearest');
    end
    % Clamp
    cmap = max(min(cmap,1),0);
end

function out = preprocess_series_with_nan_rules(arr, win)
% PREPROCESS:
% 1) Smooth using centered moving mean with window=win (uses 'omitnan').
% 2) If a **single NaN** is flanked by two finite values, replace it with
%    the smoothed value at that index.
% 3) Keep any other NaNs (runs of >=2, or edge NaNs). They remain NaN and
%    will be drawn with **0** color in the renderer.

    n = numel(arr);
    arr = arr(:)';  % row
    sm1 = movmean(arr, win, 'omitnan');  % base smoother for filling

    nan_idx  = isnan(arr);
    d        = diff([0 nan_idx 0]);
    starts   = find(d == 1);
    ends     = find(d == -1) - 1;

    fill_mask = false(1, n);   % positions to fill (isolated NaNs only)
    keep_nan  = false(1, n);   % positions to keep as NaN (runs/edges)

    for k = 1:numel(starts)
        s = starts(k); e = ends(k);
        len = e - s + 1;
        if len == 1 ...
           && s > 1 && e < n ...
           && ~isnan(arr(s-1)) && ~isnan(arr(e+1))
            % isolated NaN with finite neighbors on both sides -> fill
            fill_mask(s) = true;
        else
            % multi-NaN run OR edge NaN -> keep
            keep_nan(s:e) = true;
        end
    end

    % Fill only isolated NaNs using smoothed value
    arr_filled = arr;
    arr_filled(fill_mask) = sm1(fill_mask);

    % Final smoothing for display values
    sm2 = movmean(arr_filled, win, 'omitnan');

    % Enforce kept-NaN policy (long runs/edges stay NaN)
    sm2(keep_nan) = NaN;

    out = sm2;
end


