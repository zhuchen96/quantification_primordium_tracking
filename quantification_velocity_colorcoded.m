clear; clc;

%% USER SETTINGS -----------------------------------------------------------
current_sequence = 'sequence0605';
output_folder    = 'sequence0605_output';
video_name       = 'velocity_video';
csv_filename     = 'velocity_results.csv';   % inside output_folder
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
num_ticks     = 5;           % ticks for [vmin..vmax]
label_offset  = 5;           % px left of bar
robust_pct    = 95;          % upper percentile for vmax autoscale
% -------------------------------------------------------------------------

%% Resolve paths -----------------------------------------------------------
maskFile   = fullfile(current_sequence,'mask000.tif');
csvFile    = fullfile(output_folder,csv_filename);
frames_dir = fullfile(output_folder,'tmp_frames');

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
    slice2d = any(maskVol==labels(k),3);   % 2D silhouette across Z
    labelIdx{k} = find(slice2d(1:crop_rows, 1:crop_cols));
end

%% Read VELOCITY CSV -----------------------------------------------
T = readtable(csvFile, 'VariableNamingRule','preserve');
if ~ismember('frame', T.Properties.VariableNames)
    error('CSV must contain a "frame" column');
end
frames = T.frame; if ~isnumeric(frames), frames = table2array(frames); end
frames = frames(:);
max_time = frames(end);

% Build map label -> series, with smoothing / isolated-NaN fill
win = 5;  % moving-mean window
velMap = containers.Map();   % key 'x###' -> row vector

allVarNames = T.Properties.VariableNames;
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

        velMap(key) = arr_proc;
    end
end
fprintf('# velocity columns found: %d\n', velMap.Count);

% Collect finite values for robust scaling
vals_all = [];
ks = velMap.keys;
for i = 1:numel(ks)
    a = velMap(ks{i});
    vals_all = [vals_all, a(isfinite(a))]; 
end
vmin = 0;
vmax = prctile(vals_all, robust_pct);
if ~isfinite(vmax) || vmax <= vmin, vmax = vmin + 1; end

% Sequential colormap (HOT)
cmap = hot_256();

%% Build linear colour bar for [vmin..vmax] -------------------------------
clrbar = zeros(crop_rows, colorbar_w, 3, 'uint8');
for r = 1:crop_rows
    frac = 1 - (r-0.5)/crop_rows;            % top→bottom
    val  = vmin + frac*(vmax-vmin);
    idx  = val_to_cmap_index(val, vmin, vmax, size(cmap,1));
    clr  = uint8(round(255*cmap(idx,:)));
    clrbar(r,:,1) = clr(1); clrbar(r,:,2) = clr(2); clrbar(r,:,3) = clr(3);
end

tick_vals = linspace(vmin, vmax, num_ticks);
row_pos   = round( (1 - (tick_vals - vmin)./(vmax - vmin)) * crop_rows );
row_pos   = max(min(row_pos, crop_rows - font_size), 1);

%% Parallel setup ----------------------------------------------------------
parArg = 0;
if use_parallel && license('test','Distrib_Computing_Toolbox')
    if isempty(gcp('nocreate')), parpool; end, parArg = Inf;
end

%% Render frames -----------------------------------------------------------
fprintf('Rendering %d frames …\n', max_time);
parfor (t = 1:max_time, parArg)
    Npix = crop_rows*crop_cols;
    R = zeros(Npix,1,'single'); G = R; B = R;

    for kLab = 1:nLab
        key  = ['x' num2str(labels(kLab))];
        val  = NaN;
        if isKey(velMap, key)
            a = velMap(key);
            if t <= numel(a), val = a(t); end
        end

        if isfinite(val)
            idx = val_to_cmap_index(val, vmin, vmax, size(cmap,1));
            clr = cmap(idx,:);
        else
            clr = [0 0 0];
        end

        pix = labelIdx{kLab};
        R(pix) = max(R(pix), clr(1));
        G(pix) = max(G(pix), clr(2));
        B(pix) = max(B(pix), clr(3));
    end

    rgb = cat(3, reshape(R,[crop_rows crop_cols]), ...
                 reshape(G,[crop_rows crop_cols]), ...
                 reshape(B,[crop_rows crop_cols]));
    rgb = uint8(round(rgb*255));

    % colour bar on the right
    rgb(:, crop_cols-colorbar_w+1:crop_cols, :) = clrbar;

    % tick labels
    frameImg = rgb;
    x_lbl = crop_cols - colorbar_w - label_offset;
    y_offset = round(font_size * 0.6);
    for j = 1:num_ticks
        lbltxt = sprintf('%.2f', tick_vals(j));
        frameImg = insertText(frameImg, [x_lbl row_pos(j)+y_offset], lbltxt, ...
            'FontSize', font_size, 'TextColor', font_color, ...
            'BoxOpacity', 0, 'AnchorPoint','RightCenter');
    end
    % interval text
    frameImg = insertText(frameImg, [5 5], interval_text, ...
        'FontSize', font_size, 'TextColor', font_color, ...
        'BoxOpacity', 0, 'AnchorPoint', 'LeftTop');

    imwrite(frameImg, fullfile(frames_dir, sprintf('frame_%04d.png', t)));
end
fprintf('Frames written to %s\n', frames_dir);

function_img_to_video(frames_dir, 'frame_*.png', video_name, 30, 'mp4', true);
fprintf('Final video saved');

% ----------------------- Helper functions --------------------------------
function vol = readTiffStack(fname)
    info = imfinfo(fname); N = numel(info);
    vol = zeros(info(1).Height, info(1).Width, N, 'uint16');
    for k = 1:N, vol(:,:,k) = imread(fname, k); end
end

function idx = val_to_cmap_index(val, vmin, vmax, nColors)
    if isnan(val), idx = 1; return; end
    if vmin == vmax, idx = ceil(nColors/2); return; end
    val = max(min(val, vmax), vmin);
    frac = (val - vmin) / (vmax - vmin);
    idx = min(max(round(frac*(nColors-1)) + 1, 1), nColors);
end

function cmap = hot_256()
    cmap = hot(256);  % built-in, returns 256x3 double in [0,1]
end

function out = preprocess_series_with_nan_rules(arr, win)
    n = numel(arr); arr = arr(:)'; 
    sm1 = movmean(arr, win, 'omitnan');
    nan_idx = isnan(arr); d = diff([0 nan_idx 0]);
    starts = find(d==1); ends = find(d==-1)-1;
    fill_mask = false(1,n); keep_nan = false(1,n);
    for k = 1:numel(starts)
        s = starts(k); e = ends(k); len = e-s+1;
        if len==1 && s>1 && e<n && ~isnan(arr(s-1)) && ~isnan(arr(e+1))
            fill_mask(s) = true;
        else
            keep_nan(s:e) = true;
        end
    end
    arr_filled = arr; arr_filled(fill_mask) = sm1(fill_mask);
    sm2 = movmean(arr_filled, win, 'omitnan');
    sm2(keep_nan) = NaN;
    out = sm2;
end