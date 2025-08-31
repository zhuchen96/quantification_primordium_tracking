clear;
clc;

%% === Inputs ===
current_sequence = 'sequence0605';
output_folder    = 'sequence0605_output';
% 460 for sequence1, 300 for sequence2, 350 for sequence3, 293 for sequence4
% 320 for sequence0501, 380 for sequence0507, 355 for sequence0515
% 330 for sequence0517, 350 for sequence0522, 350 for sequence0528
% 320 for sequence0605
sequence_length = 320;
target_apical_num = 2;     % which apical boundary to use (from left)
mutant = true;
video_name = 'hist_video';
frames_dir = fullfile(output_folder, "tmp_folder");

if ~exist(frames_dir,'dir'), mkdir(frames_dir); end

%% === Load mitosis information ===
jsonText = fileread(fullfile(current_sequence, 'mitosis_info.json'));
dataStruct = jsondecode(jsonText);

%% === Build child-parent pairs (x-format ids) ===
children = dataStruct.Children;
childIDs = fieldnames(children);

child_parent_pairs = cell(length(childIDs), 2);  % {ChildID_number, ParentID_number}
for i = 1:length(childIDs)
    child_id = childIDs{i};
    parent_id_num = children.(child_id).ParentID;                % numeric
    child_parent_pairs{i,1} = str2double(child_id(2:end));       % numeric from 'xNNN'
    child_parent_pairs{i,2} = parent_id_num;
end

%% === Parent -> list of children (x-format) ===
parent_to_child_map = containers.Map();
for i = 1:size(child_parent_pairs, 1)
    child_id  = ['x', num2str(child_parent_pairs{i,1})];
    parent_id = ['x', num2str(child_parent_pairs{i,2})];

    if isKey(parent_to_child_map, parent_id)
        lst = parent_to_child_map(parent_id);
        lst{end+1} = child_id;
        parent_to_child_map(parent_id) = lst;
    else
        parent_to_child_map(parent_id) = {child_id};
    end
end

%% === Load cell coordinates ===
jsonText = fileread(fullfile(current_sequence, 'cell_information.json'));
dataStruct = jsondecode(jsonText);
data = dataStruct.cell_information;

%% Prepare cell coordinates list
cellIDs = fieldnames(data);                     % keys in x-format
all_positions = containers.Map();               % key -> 1xT cell of [z y x] vectors
for i = 1:length(cellIDs)
    all_positions(cellIDs{i}) = cell(1, sequence_length);
end

for tf = 0:sequence_length-1
    tf_str = ['x', num2str(tf)];
    for i = 1:length(cellIDs)
        key = cellIDs{i};
        pos_list = all_positions(key);
        if isfield(data.(key), tf_str)
            pos_list{tf+1} = data.(key).(tf_str).centroid;
        end
        all_positions(key) = pos_list;
    end
end

%% === Cells present at first time frame (to define groups by initial z) ===
first_positions = containers.Map();
keys_all = keys(all_positions);
for i = 1:length(keys_all)
    key = keys_all{i};
    traj = all_positions(key);
    if ~isempty(traj{1})
        first_positions(key) = traj{1};  % initial position
    end
end
keys_list = keys(first_positions);

%% === If it's not a mutant, read the apical construction point information from file ===
if ~mutant
    file_list = dir(fullfile(current_sequence, 'apical_trajectory_center_*.txt'));
    file_names = {file_list.name};
    
    % sort numerically by the embedded number
    file_nums = zeros(size(file_names));
    for i = 1:length(file_names)
        tokens = regexp(file_names{i}, '\d+', 'match');
        file_nums(i) = str2double(tokens{1});
    end
    [~, sorted_idx] = sort(file_nums);
    file_names = file_names(sorted_idx);
    
    coordinates_list = {};
    for i = 1:length(file_names)
        file_path = fullfile(file_list(i).folder, file_names{i});
        coords = load(file_path);                % columns: [z y x]
        coordinates_list{end+1} = coords(i,3);  
    end
    
    coords = cell2mat(coordinates_list); 
    target_apical = coords(end-(target_apical_num-1));
    next_apical   = coords(end-target_apical_num);
    middle_pos    = round((next_apical - target_apical) / 2);
    
    %% === Partition cells into neuromast by initial x ===
    
    % --- Build neuromast by initial x ---
    neuromast  = containers.Map();
    
    for i = 1:numel(keys_list)
        key     = keys_list{i};
        all_pos = all_positions(key);
        first_p = first_positions(key);
        x0      = first_p(3);
    
        if x0 < target_apical + middle_pos && x0 > target_apical - middle_pos
            neuromast(key) = all_pos;
        end
    end
else
    if current_sequence == "sequence0501"
        target_x = 265;
    elseif current_sequence == "sequence0507"
        target_x = 228;
    elseif current_sequence == "sequence0515"
        target_x = 530;
    elseif current_sequence == "sequence0517"
        target_x = 497;
    elseif current_sequence == "sequence0522"
        target_x = 219;
    elseif current_sequence == "sequence0528"
        target_x = 228;
    elseif current_sequence == "sequence0605"
        target_x = 300;
    end 

    % Collect initial X for all cells present at frame 1
    x0 = zeros(1, numel(keys_list));
    for i = 1:numel(keys_list)
        first_p = first_positions(keys_list{i});
        x0(i) = first_p(3);  % third coord = X
    end

    % Distances to target_x and select closest 25%
    d = abs(x0 - target_x);
    [~, sort_idx] = sort(d, 'ascend');

    K = max(1, round(0.25 * numel(keys_list)));   % 25% of first-frame cells
    sel_keys = keys_list(sort_idx(1:K));

    % Build neuromast dict using the selected keys
    neuromast = containers.Map();
    for j = 1:numel(sel_keys)
        key = sel_keys{j};
        neuromast(key) = all_positions(key);
    end
end

%% --- Define reference as the 20 rightmost cells by X at t=1 ---
reference = containers.Map();

% Collect initial X for all cells present at frame 1
x0 = zeros(1, numel(keys_list));
for i = 1:numel(keys_list)
    first_p = first_positions(keys_list{i});
    x0(i) = first_p(3);    % X coordinate at the first frame
end

% Sort by descending X and take top K (up to 20)
[~, sort_idx] = sort(x0, 'descend');
K = min(20, numel(sort_idx));
rightmost_keys = keys_list(sort_idx(1:K));

% Populate reference with those tracks
for j = 1:numel(rightmost_keys)
    key = rightmost_keys{j};
    reference(key) = all_positions(key);
end

%% === Define rest cells (not in neuromast or primordium) ===
other = containers.Map();

for i = 1:numel(keys_list)
    key = keys_list{i};
    if ~isKey(neuromast, key) && ~isKey(reference, key)
        other(key) = all_positions(key);
    end
end

%% Get neuromast cell percentage
num_total_cells = length(first_positions.keys());
num_neuromast_cells = length(neuromast.keys());

fprintf('\n=== Cell Group Statistics BEFORE Mitosis Handling ===\n');
fprintf('Total cell count at t=0: %d\n', num_total_cells);

fprintf('Neuromast cells: %d (%.2f%%)\n', ...
    num_neuromast_cells, 100 * num_neuromast_cells / num_total_cells);

%% === Handle divisions: replace parent tracks by merged parent/child for all groups ===
other = replace_parents_with_children(other, all_positions, parent_to_child_map, sequence_length);
neuromast  = replace_parents_with_children(neuromast,  all_positions, parent_to_child_map, sequence_length);
reference  = replace_parents_with_children(reference,  all_positions, parent_to_child_map, sequence_length);

%% === Compute REFERENCE mean direction (per frame) ===
num_frames = sequence_length - 1;
ref_dir = compute_mean_direction_for_group(reference, num_frames);

%% === Visualization ===
visualize_reference_slider_multi(neuromast, reference, other, sequence_length, frames_dir, ref_dir)
fprintf('Frames written to %s\n', frames_dir);

function_img_to_video(frames_dir, 'frame_*.png', video_name, 30, 'mp4', true);
fprintf('Final video saved');

function visualize_reference_slider_multi(neuromast, reference, other, sequence_length, frames_dir, ref_dir)
% Export of per-frame visualizations:
% - Left: scatter of Primordium (Reference), Neuromast (X=3rd coord, Y=2nd)
% - Right: two circular histograms (rose charts) for Primordium (Reference) / Neuromast,
%          showing angles RELATIVE to the provided reference direction (ref_dir).
%
% Saves PNGs to fullfile(output_folder,'frame_figures').

    % --------- CONFIG ----------
    idxX = 3;                      % horizontal axis = 3rd coord
    idxY = 2;                      % vertical axis = 2nd coord
    imgW = 3000; imgH = 350;       % axis limits for scatter
    nFrames = sequence_length;

    % Colors & labels
    labels = {'Neuromast','Primordium', 'Other'};
    colors = {[0.85 0.1 0.1], [0 0.45 0.74], [0.80 0.80 0.80]};  % blue, red, green

    % Direction bins (8 sectors, centered on 0°, 45°, 90°, ...)
    binEdgesDeg = -22.5:45:360-22.5;   % [-22.5, 22.5, 67.5, ..., 337.5]
    binEdgesRad = deg2rad(binEdgesDeg);
    nBins = numel(binEdgesDeg) - 1;

    % --------- PREP: maps -> dense matrices for speed ----------
    [Xn, Yn] = mapToXY(neuromast,  nFrames, idxX, idxY);
    [Xr, Yr] = mapToXY(reference,   nFrames, idxX, idxY);
    [Xo, Yo] = mapToXY(other,       nFrames, idxX, idxY);

    % Displacements (t -> t+1)
    dXn = diff(Xn,1,2); dYn = diff(Yn,1,2);
    dXr = diff(Xr,1,2); dYr = diff(Yr,1,2);

    % Angles per frame (1..nFrames-1); last frame reuses n-1
    angP = atan2d(dYr, dXr); angP(angP<0) = angP(angP<0)+360;  % reference-group step angles
    angN = atan2d(dYn, dXn); angN(angN<0) = angN(angN<0)+360;  % neuromast step angles

    % --------- Reference angle from provided ref_dir ----------
    % ref_dir is 3 x (sequence_length-1); project to (idxX, idxY) plane
    refDeg = NaN(1, nFrames);
    num_frames_dir = size(ref_dir, 2);   % typically sequence_length-1
    Tlim = min(num_frames_dir, nFrames-1);
    for t = 1:Tlim
        rx = ref_dir(idxX, t);
        ry = ref_dir(idxY, t);
        if isfinite(rx) && isfinite(ry) && hypot(rx, ry) > 0
            a = atan2d(ry, rx);
            if a < 0, a = a + 360; end
            refDeg(t) = a;
        end
    end
    if nFrames >= 2
        if isnan(refDeg(nFrames)) && ~isnan(refDeg(nFrames-1))
            refDeg(nFrames) = refDeg(nFrames-1);
        end
    else
        refDeg(nFrames) = NaN;
    end

    % Precompute relative hist counts per frame
    countsP = zeros(nFrames, nBins);   % top rose (currently uses reference-group steps)
    countsN = zeros(nFrames, nBins);   % bottom rose (neuromast steps)
    for t = 1:nFrames
        if t < nFrames
            ap = angP(:,t); an = angN(:,t);
        elseif nFrames > 1
            ap = angP(:,t-1); an = angN(:,t-1);
        else
            ap = []; an = [];
        end
        r0 = refDeg(t);
        if ~isempty(ap) && ~isnan(r0)
            rp = mod(ap - r0 + 360, 360);
            rp = rp(isfinite(rp));
            if ~isempty(rp), countsP(t,:) = histcounts(rp, binEdgesDeg); end
        end
        if ~isempty(an) && ~isnan(r0)
            rn = mod(an - r0 + 360, 360);
            rn = rn(isfinite(rn));
            if ~isempty(rn), countsN(t,:) = histcounts(rn, binEdgesDeg); end
        end
    end

    % --------- BUILD FIGURE ONCE (off-screen) ----------
    hFig = figure('Name','Batch export (relative directions)', 'NumberTitle','off', ...
                  'Position',[40 70 1280 580], 'Visible','off', 'Renderer','opengl');

    % Scatter axes (left)
    hAx = axes('Parent',hFig,'Position',[0.05 0.22 0.58 0.72]);
    xlabel(hAx,'X'); ylabel(hAx,'Y');
    set(hAx,'YDir','reverse'); axis(hAx,'equal'); grid(hAx,'on'); hold(hAx,'on');
    xlim(hAx,[0 imgW]); ylim(hAx,[0 imgH]);

    % 3 scatters
    hN = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{1});
    hR = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{2});
    hO = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{3});
    legend(hAx, [hN hR hO], labels, 'Location','southoutside','Orientation','horizontal');

    % Two rose-chart axes on the right (Cartesian wedges)
    axRose1 = axes('Parent',hFig,'Position',[0.72 0.62 0.25 0.32]); % Primordium (title)
    axRose2 = axes('Parent',hFig,'Position',[0.72 0.22 0.25 0.32]); % Neuromast
    for ax = [axRose1 axRose2]
        axis(ax,'equal'); axis(ax,[-1.2 1.2 -1.2 1.2]); hold(ax,'on');
        ax.XTick = []; ax.YTick = []; ax.Box = 'on';
        ax.Color = [1 1 1];

        % Radial circles
        theta = linspace(0, 2*pi, 361);
        for r = 0.25:0.25:1
            plot(ax, cos(theta)*r, sin(theta)*r, 'Color',[0.8 0.8 0.8]);
        end

        % Spokes at bin boundaries (-22.5:45:337.5)
        for ang = -22.5:45:337.5
            plot(ax, [0 cosd(ang)], [0 sind(ang)], 'Color',[0.8 0.8 0.8]);
        end

        % Degree labels at bin centers (0,45,90,135,±180,-135,-90,-45)
        binCenters = [0 45 90 135 180 -135 -90 -45];
        for ang = binCenters
            txt = sprintf('%d°', ang);
            if ang == 180, txt = '±180°'; end   % show ±180 instead of 180
            text(ax, 1.05*cosd(ang), 1.05*sind(ang), txt, ...
                'HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontSize',8, 'Color',[0.3 0.3 0.3]);
        end
    end
    t1 = title(axRose1,'Primordium (relative to reference)');
    t2 = title(axRose2,'Neuromast (relative to reference)');
    t1.Position(2) = t1.Position(2) + 0.02;
    t2.Position(2) = t2.Position(2) + 0.02;
    % 0° reference line (to the right)
    plot(axRose1, [0 1], [0 0], 'k-');
    plot(axRose2, [0 1], [0 0], 'k-');

    % Prebuild 8 wedge patches per rose chart (unit radius; scale per frame)
    wedge1 = gobjects(nBins,1);
    wedge2 = gobjects(nBins,1);
    for b = 1:nBins
        th1 = binEdgesRad(b); th2 = binEdgesRad(b+1);
        th = [th1 linspace(th1,th2,5) th2 th1];
        r  = [0   ones(1,5)           0   0 ];
        [x,y] = pol2cart(th, r);
        wedge1(b) = patch(axRose1, x, y, colors{2}, 'EdgeColor','none', 'FaceAlpha',1);
        wedge2(b) = patch(axRose2, x, y, colors{1}, 'EdgeColor','none', 'FaceAlpha',1);
    end

    % --------- Helper: update wedges by counts (scale radius) ----------
    function updateWedges(ax, wedges, counts)
        rmax = max(max(counts), 1);
        s = 1 / rmax; % largest bin reaches radius=1
        for bb = 1:numel(wedges)
            th1 = binEdgesRad(bb); th2 = binEdgesRad(bb+1);
            th = [th1 linspace(th1,th2,5) th2 th1];
            r  = [0   ones(1,5)*counts(bb)*s   0   0 ];
            [x,y] = pol2cart(th, r);
            set(wedges(bb), 'XData', x, 'YData', y);
        end
        axis(ax,'equal'); axis(ax,[-1 1 -1 1]);
    end

    % --------- LOOP: update & export every frame ----------
    for t = 1:nFrames
        % Scatter positions (frame t)
        set(hN,'XData',Xn(:,t),'YData',Yn(:,t));
        set(hR,'XData',Xr(:,t),'YData',Yr(:,t));
        set(hO,'XData',Xo(:,t),'YData',Yo(:,t));
        title(hAx, sprintf('Frame %d', t));

        % Rose charts (relative hist counts)
        updateWedges(axRose1, wedge1, countsP(t,:));
        updateWedges(axRose2, wedge2, countsN(t,:));

        % Grab frame buffer and save
        fr = getframe(hFig);
        imwrite(fr.cdata, fullfile(frames_dir, sprintf('frame_%04d.png', t)));
    end
end

% ---------- Local helper ----------
function [X,Y] = mapToXY(m, nFrames, idxX, idxY)
    k = m.keys(); n = numel(k);
    X = nan(n, nFrames); Y = nan(n, nFrames); valid = false(n,1);
    for i = 1:n
        traj = m(k{i});
        for t = 1:nFrames
            c = traj{t};
            if ~isempty(c) && numel(c) >= max(idxX,idxY)
                X(i,t) = c(idxX); Y(i,t) = c(idxY); valid(i) = true;
            end
        end
    end
    X = X(valid,:); Y = Y(valid,:);
end

%% Replace the parent cell in the group with two daughter cell tracjories
function group_out = replace_parents_with_children(group_in, all_positions, parent_to_child_map, sequence_length)
    group_out = group_in;
    keys_g = keys(group_in);
    for i = 1:numel(keys_g)
        key = keys_g{i};
        if isKey(parent_to_child_map, key)
            parent_traj = all_positions(key);
            remove(group_out, key);

            kids = parent_to_child_map(key);
            if ischar(kids); kids = {kids}; end

            for j = 1:numel(kids)
                child_key = kids{j};
                if isKey(all_positions, child_key)
                    child_traj = all_positions(child_key);
                    combined = cell(1, sequence_length);
                    for t = 1:sequence_length
                        if ~isempty(child_traj{t})
                            combined{t} = child_traj{t};
                        else
                            combined{t} = parent_traj{t};
                        end
                    end
                    group_out(child_key) = combined;
                end
            end
        end
    end
end

%% Calculate the average direction of a given group of cells
function mean_dir = compute_mean_direction_for_group(group_dict, num_frames)
    % Returns 3 x num_frames mean direction vectors (may include NaNs)
    keys_g = keys(group_dict);
    mean_dir = NaN(3, num_frames);
    for t = 1:num_frames
        V = [];
        for i = 1:numel(keys_g)
            traj = group_dict(keys_g{i});
            p1 = traj{t};   p2 = traj{t+1};
            if ~isempty(p1) && ~isempty(p2)
                v = p2 - p1;
                n = norm(v);
                if n > 0, V(:, end+1) = v(:) / n; end
            end
        end
        if ~isempty(V)
            avg_v = mean(V, 2);
            nv = norm(avg_v);
            if nv > 0, avg_v = avg_v / nv; else, avg_v = [NaN;NaN;NaN]; end
            mean_dir(:, t) = avg_v;
        end
    end
end