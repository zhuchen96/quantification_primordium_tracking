clear; clc;

%% USER SETTINGS -----------------------------------------------------------
current_sequence = 'sequence0605';
output_folder    = 'sequence0605_output';
video_name       = 'msrd_video';
csv_filename     = 'msrd_results.csv';   % inside output_folder
fps              = 5;
use_parallel     = true;

% Crop window -------------------------------------------------------------
crop_rows = 1000;
crop_cols = 1000;    % must exceed colour‑bar + labels width

% Overlay / colour‑bar params ---------------------------------------------
interval_text = 'Time interval: 1.5 min';
font_size     = 20;
font_color    = [255 255 255];
colorbar_w    = 40;         % px
num_ticks     = 5;          % how many numeric tick labels
label_offset  = 5;          % px left of bar
small_eps     = 1e-6;       % avoid log(0)
% -------------------------------------------------------------------------

%% Resolve paths -----------------------------------------------------------
maskFile  = fullfile(current_sequence,'mask000.tif');
csvFile   = fullfile(output_folder,csv_filename);
frames_dir= fullfile(output_folder,"tmp_folder");

if ~isfile(maskFile), error('Mask file "%s" missing',maskFile); end
if ~isfile(csvFile ), error('CSV "%s" missing',csvFile ); end
if ~exist(frames_dir,'dir'), mkdir(frames_dir); end

%% Load mask volume & crop limits -----------------------------------------
maskVol = readTiffStack(maskFile); [H,W,Z] = size(maskVol);
crop_rows = min(crop_rows,H); crop_cols = min(crop_cols,W);
assert(crop_cols > colorbar_w + label_offset + 30,'Increase crop_cols to fit bar+labels');
fprintf('Volume %d×%d×%d  →  Crop %d×%d\n',H,W,Z,crop_rows,crop_cols);

%% Pre‑compute label pixel indices ----------------------------------------
labels = unique(maskVol(:)); labels(labels==0)=[]; nLab=numel(labels);
labelIdx = cell(nLab,1);
for k=1:nLab
    slice2d = any(maskVol==labels(k),3);
    labelIdx{k} = find(slice2d(1:crop_rows,1:crop_cols));
end

%% Parse MSRD averages -----------------------------------------------------
T = readtable(csvFile,'VariableNamingRule','preserve');
avgTbl = T(isnan(T.neighbor),:);
msrd   = containers.Map();
for i = 1:height(avgTbl)
    key  = ['x' num2str(avgTbl.label(i))];
    arr  = table2array(avgTbl(i,3:end));
    arr  = arr(1:find(~isnan(arr),1,'last'));
    msrd(key) = arr;
end
allKeys  = msrd.keys;
max_time = max(cellfun(@(k) numel(msrd(k)), allKeys));
max_val  = max(cellfun(@(k) max(msrd(k),[],'omitnan'), allKeys));

% Find smallest positive MSRD (for lower bound of bar)
min_pos = inf;
for i = 1:numel(allKeys)
    vals = msrd(allKeys{i});
    pos_vals = vals(vals > 0);
    if ~isempty(pos_vals)
        min_pos = min(min_pos, min(pos_vals));
    end
end
if ~isfinite(min_pos) || min_pos <= 0, min_pos = small_eps; end

cmap = jet(256);

%% Build colour bar (log‑scaled) ------------------------------------------
log_max = log10(max_val + small_eps);
log_min = log10(min_pos + small_eps);
clrbar  = zeros(crop_rows,colorbar_w,3,'uint8');
for r = 1:crop_rows
    nv  = 1 - (r-0.5)/crop_rows;           % 0..1 top→bottom (log space)
    idx = min(max(round(nv*255)+1,1),256);
    clr = uint8(round(255*cmap(idx,:)));
    clrbar(r,:,1)=clr(1); clrbar(r,:,2)=clr(2); clrbar(r,:,3)=clr(3);
end

%% Tick labels (log‑spaced values) ----------------------------------------
log_vals   = linspace(log_max,log_min,num_ticks);
msrd_ticks = 10.^log_vals;                % original values for labels
row_pos    = round( (1 - (log_vals-log_min)./(log_max-log_min)) * crop_rows );

% Shift labels downward so first one is fully visible
row_pos = row_pos + font_size;            % simple vertical offset
row_pos = max(min(row_pos, crop_rows - font_size), 1);

%% Parallel frame generation ----------------------------------------------
parArg = 0;
if use_parallel && license('test','Distrib_Computing_Toolbox')
    if isempty(gcp('nocreate')), parpool; end, parArg = Inf;
end

fprintf('Rendering %d frames …\n',max_time);
parfor (t = 2:max_time, parArg)
    % RGB buffers as flat vectors
    Npix = crop_rows*crop_cols; R=zeros(Npix,1,'single'); G=R; B=R;
    for kLab = 1:nLab
        key=['x' num2str(labels(kLab))];
        val = NaN;
        if isKey(msrd,key)
            arr = msrd(key);
            if t<=numel(arr), val = arr(t); end
        end
        if val>0
            nv = log10(val+small_eps) / log_max;
            idx = min(max(round(nv*255)+1,1),256);
            clr = cmap(idx,:);
        else
            clr = [1 1 1];
        end
        idxPix = labelIdx{kLab};
        R(idxPix) = max(R(idxPix),clr(1));
        G(idxPix) = max(G(idxPix),clr(2));
        B(idxPix) = max(B(idxPix),clr(3));
    end
    rgb = cat(3,reshape(R,[crop_rows crop_cols]),reshape(G,[crop_rows crop_cols]),reshape(B,[crop_rows crop_cols]));
    rgb = uint8(round(rgb*255));

    % Insert colour bar
    rgb(:,crop_cols-colorbar_w+1:crop_cols,:) = clrbar;

    % Insert tick labels (left of bar)
    frame = rgb;
    x_lbl = crop_cols - colorbar_w - label_offset;
    for j = 1:num_ticks
        lbl = sprintf('%.2g',msrd_ticks(j));
        frame = insertText(frame,[x_lbl row_pos(j)],lbl,'FontSize',font_size,'TextColor',font_color,'BoxOpacity',0,'AnchorPoint','RightCenter');
    end

    % Interval text
    frame = insertText(frame,[5 5],interval_text,'FontSize',font_size,'TextColor',font_color,'BoxOpacity',0,'AnchorPoint','LeftTop');

    imwrite(frame,fullfile(frames_dir,sprintf('frame_%04d.png',t)));
end
fprintf('Frames written to %s\n',frames_dir);

function_img_to_video(frames_dir, 'frame_*.png', video_name, 30, 'mp4', true);
fprintf('Final video saved');

% %% ----------------------- Helper functions --------------------------------
function vol = readTiffStack(fname)
info = imfinfo(fname); N = numel(info); vol = zeros(info(1).Height,info(1).Width,N,'uint16');
for k = 1:N, vol(:,:,k) = imread(fname,k); end
end

