clear;
clc;

%% === Inputs ===
current_sequence = 'sequence4';
output_folder    = 'sequence4_output';
% 460 for sequence1, 300 for sequence2, 350 for sequence3, 293 for sequence4
% 320 for sequence0501, 380 for sequence0507, 355 for sequence0515
% 330 for sequence0517, 350 for sequence0522, 350 for sequence0528
% 320 for sequence0605
sequence_length = 293;
video_name       = 'Zspread_video';
target_apical_num = 2;     % which apical boundary to use (from left)
mutant = false;

% Output CSV (per-frame mean per-cell cosine similarities)
if ~exist(output_folder, 'dir'); mkdir(output_folder); end
csv_filename = fullfile(output_folder, 'thickness_results.csv');
framesDir = fullfile(output_folder, sprintf('tmp_folder'));
if ~exist(framesDir,'dir'), mkdir(framesDir); end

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

%% === Cells present at first time frame ===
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

%% --- Define INTER group: cells with initial X between neuromast and primordium ---
inter = containers.Map();

% Get initial X for all first-frame cells
x0_all = zeros(1, numel(keys_list));
for i = 1:numel(keys_list)
    first_p = first_positions(keys_list{i});
    x0_all(i) = first_p(3);  % third coord = X at t=1
end

% Compute boundary X from the two groups (based on initial positions)
% left boundary  = max X of neuromast
% right boundary = min X of primordium (reference)
left_bound  = -inf;
right_bound = +inf;

if ~isempty(neuromast)
    neu_keys = neuromast.keys();
    nx = NaN(1, numel(neu_keys));
    for i = 1:numel(neu_keys)
        p = first_positions(neu_keys{i});
        nx(i) = p(3);
    end
    left_bound = max(nx);   % everything to the right of neuromast
end

if ~isempty(reference)
    pr_keys = reference.keys();
    px = NaN(1, numel(pr_keys));
    for i = 1:numel(pr_keys)
        p = first_positions(pr_keys{i});
        px(i) = p(3);
    end
    right_bound = min(px);  % everything to the left of primordium
end

% Select cells strictly between the two boundaries, excluding existing groups
for i = 1:numel(keys_list)
    key = keys_list{i};
    x0  = x0_all(i);

    if x0 > left_bound && x0 < right_bound ...
            && ~isKey(neuromast, key) && ~isKey(reference, key)
        inter(key) = all_positions(key);
    end
end

% Optional: handle degenerate boundary ordering (no gap between groups)
if left_bound >= right_bound
    % No valid "between" region; ensure 'inter' is empty
    inter = containers.Map();
end

%% === Define rest cells (not in neuromast or primordium) ===
other = containers.Map();

for i = 1:numel(keys_list)
    key = keys_list{i};
    if ~isKey(neuromast, key) && ~isKey(reference, key) && ~isKey(inter, key)
        other(key) = all_positions(key);
    end
end

neuromast_parents0  = neuromast.keys();
primordium_parents0 = reference.keys();
inter_parents0 = inter.keys();

%% === Handle divisions: replace parent tracks by merged parent/child for all groups ===
reference  = replace_parents_with_children(reference,  all_positions, parent_to_child_map, sequence_length);
neuromast  = replace_parents_with_children(neuromast,  all_positions, parent_to_child_map, sequence_length);
inter  = replace_parents_with_children(inter,  all_positions, parent_to_child_map, sequence_length);
other  = replace_parents_with_children(other,  all_positions, parent_to_child_map, sequence_length);

% === Compute average z-plane over all cells at each time frame ===
mean_z_plane = zeros(1, sequence_length);
all_keys = keys(all_positions);  % Extract once to avoid inline call

for t = 1:sequence_length
    z_values = [];
    for i = 1:length(all_keys)
        key = all_keys{i};
        traj = all_positions(key);
        if ~isempty(traj{t})
            z_values(end+1) = traj{t}(1);  % Extract z-coordinate
        end
    end

    if ~isempty(z_values)
        mean_z_plane(t) = mean(z_values);
    else
        mean_z_plane(t) = NaN;
    end
end

% === Compute average absolute z-distance to plane for neuromast ===
neuromast_keys = keys(neuromast);
neuromast_z_dist = zeros(1, sequence_length);

for t = 1:sequence_length
    z_plane = mean_z_plane(t);
    if isnan(z_plane)
        neuromast_z_dist(t) = NaN;
        continue;
    end

    distances = [];
    for i = 1:numel(neuromast_keys)
        key = neuromast_keys{i};
        traj = neuromast(key);
        if ~isempty(traj{t})
            z = traj{t}(1);
            distances(end+1) = abs(z - z_plane);
        end
    end

    if ~isempty(distances)
        neuromast_z_dist(t) = mean(distances);
    else
        neuromast_z_dist(t) = NaN;
    end
end

% === Compute average absolute z-distance to plane for primordium ===
primordium_keys = keys(reference);
primordium_z_dist = zeros(1, sequence_length);

for t = 1:sequence_length
    z_plane = mean_z_plane(t);
    if isnan(z_plane)
        primordium_z_dist(t) = NaN;
        continue;
    end

    distances = [];
    for i = 1:numel(primordium_keys)
        key = primordium_keys{i};
        traj = reference(key);
        if ~isempty(traj{t})
            z = traj{t}(1);
            distances(end+1) = abs(z - z_plane);
        end
    end

    if ~isempty(distances)
        primordium_z_dist(t) = mean(distances);
    else
        primordium_z_dist(t) = NaN;
    end
end

% === Compute average absolute z-distance to plane for inter ===
inter_keys = keys(inter);
inter_z_dist = zeros(1, sequence_length);

for t = 1:sequence_length
    z_plane = mean_z_plane(t);
    if isnan(z_plane)
        inter_z_dist(t) = NaN;
        continue;
    end

    distances = [];
    for i = 1:numel(inter_keys)
        key = inter_keys{i};
        traj = inter(key);
        if ~isempty(traj{t})
            z = traj{t}(1);
            distances(end+1) = abs(z - z_plane);
        end
    end

    if ~isempty(distances)
        inter_z_dist(t) = mean(distances);
    else
        inter_z_dist(t) = NaN;
    end
end

smooth_window = 10;
neuromast_z_dist = movmean(neuromast_z_dist, smooth_window, 'omitnan');
primordium_z_dist = movmean(primordium_z_dist, smooth_window, 'omitnan');
inter_z_dist = movmean(inter_z_dist, smooth_window, 'omitnan');

% === Plot the average z-distance to plane ===
frames = 1:sequence_length;

h1 = figure('Visible','on');
plot(frames, neuromast_z_dist, 'r', 'LineWidth', 1.5);
hold on;
plot(frames, primordium_z_dist, 'b', 'LineWidth', 1.5);
plot(frames, inter_z_dist, 'g', 'LineWidth', 1.5);
xlabel('Frame', 'FontSize', 14);
ylabel('Mean |Z - Z_{plane}|', 'FontSize', 14);
legend('Neuromast', 'Primordium', 'Inter-Neuromast', 'FontSize', 12);
title('Average Z-Distance to Global Z-Plane Over Time', 'FontSize', 16);
grid on;
savefig(h1, fullfile(output_folder, 'Zspread_globalmean.fig'));
%exportgraphics(h1, fullfile(output_folder, 'Zspread_globalmean.png'), 'Resolution',300);
close(h1);

% === Compute average z-coordinate of each group over time ===
neuromast_z = zeros(1, sequence_length);
primordium_z = zeros(1, sequence_length);
inter_z = zeros(1, sequence_length);

% Neuromast z
for t = 1:sequence_length
    z_values = [];
    for i = 1:numel(neuromast_keys)
        key = neuromast_keys{i};
        traj = neuromast(key);
        if ~isempty(traj{t})
            z_values(end+1) = traj{t}(1);
        end
    end
    if ~isempty(z_values)
        neuromast_z(t) = mean(z_values);
    else
        neuromast_z(t) = NaN;
    end
end

% Primordium z
for t = 1:sequence_length
    z_values = [];
    for i = 1:numel(primordium_keys)
        key = primordium_keys{i};
        traj = reference(key);
        if ~isempty(traj{t})
            z_values(end+1) = traj{t}(1);
        end
    end
    if ~isempty(z_values)
        primordium_z(t) = mean(z_values);
    else
        primordium_z(t) = NaN;
    end
end

% Other z
for t = 1:sequence_length
    z_values = [];
    for i = 1:numel(inter_keys)
        key = inter_keys{i};
        traj = inter(key);
        if ~isempty(traj{t})
            z_values(end+1) = traj{t}(1);
        end
    end
    if ~isempty(z_values)
        inter_z(t) = mean(z_values);
    else
        inter_z(t) = NaN;
    end
end

% % === Plot average z-coordinate over time for each group ===
% frames = 1:sequence_length;
% 
% figure;
% plot(frames, neuromast_z, 'r', 'LineWidth', 1.5);
% hold on;
% plot(frames, primordium_z, 'b', 'LineWidth', 1.5);
% plot(frames, inter_z, 'g', 'LineWidth', 1.5);
% plot(frames, mean_z_plane, 'b--', 'LineWidth', 1.2);
% xlabel('Frame', 'FontSize', 14);
% ylabel('Mean Z Position', 'FontSize', 14);
% legend('Neuromast', 'Primordium', 'Inter-Neuromast', 'Global Z Plane', 'FontSize', 12);
% title('Average Z-Position of Cell Groups Over Time', 'FontSize', 16);
% grid on;

% === Also print global mean values ===
mean_z_neuromast   = mean(neuromast_z, 'omitnan');
mean_z_primordium  = mean(primordium_z, 'omitnan');
mean_z_inter       = mean(inter_z, 'omitnan');
mean_z_global      = mean(mean_z_plane, 'omitnan');

fprintf('\n--- Mean Z Summary ---\n');
fprintf('Neuromast mean Z:    %.3f\n', mean_z_neuromast);
fprintf('Primordium mean Z:   %.3f\n', mean_z_primordium);
fprintf('Inter-neuromast mean Z:   %.3f\n', mean_z_inter);
fprintf('Global mean Z-plane: %.3f\n', mean_z_global);

% === Compute intra-group Z spread (distance to group average Z) ===
neuromast_z_spread = zeros(1, sequence_length);
primordium_z_spread = zeros(1, sequence_length);
inter_z_spread = zeros(1, sequence_length);

% Neuromast spread
for t = 1:sequence_length
    group_mean = neuromast_z(t);
    if isnan(group_mean)
        neuromast_z_spread(t) = NaN;
        continue;
    end

    distances = [];
    for i = 1:numel(neuromast_keys)
        key = neuromast_keys{i};
        traj = neuromast(key);
        if ~isempty(traj{t})
            z = traj{t}(1);
            distances(end+1) = abs(z - group_mean);
        end
    end

    if ~isempty(distances)
        neuromast_z_spread(t) = mean(distances);
    else
        neuromast_z_spread(t) = NaN;
    end
end

% Primordium spread
for t = 1:sequence_length
    group_mean = primordium_z(t);
    if isnan(group_mean)
        primordium_z_spread(t) = NaN;
        continue;
    end

    distances = [];
    for i = 1:numel(primordium_keys)
        key = primordium_keys{i};
        traj = reference(key);
        if ~isempty(traj{t})
            z = traj{t}(1);
            distances(end+1) = abs(z - group_mean);
        end
    end

    if ~isempty(distances)
        primordium_z_spread(t) = mean(distances);
    else
        primordium_z_spread(t) = NaN;
    end
end

% Inter spread
for t = 1:sequence_length
    group_mean = inter_z(t);
    if isnan(group_mean)
        inter_z_spread(t) = NaN;
        continue;
    end

    distances = [];
    for i = 1:numel(inter_keys)
        key = inter_keys{i};
        traj = inter(key);
        if ~isempty(traj{t})
            z = traj{t}(1);
            distances(end+1) = abs(z - group_mean);
        end
    end

    if ~isempty(distances)
        inter_z_spread(t) = mean(distances);
    else
        inter_z_spread(t) = NaN;
    end
end

neuromast_z_spread = movmean(neuromast_z_spread, smooth_window, 'omitnan');
primordium_z_spread = movmean(primordium_z_spread, smooth_window, 'omitnan');
inter_z_spread = movmean(inter_z_spread, smooth_window, 'omitnan');

% === Plot: Z-distance to group's own average Z ===
frames = 1:sequence_length;

h2 = figure('Visible','on');
plot(frames, neuromast_z_spread, 'r', 'LineWidth', 1.5);
hold on;
plot(frames, primordium_z_spread, 'b', 'LineWidth', 1.5);
plot(frames, inter_z_spread, 'g', 'LineWidth', 1.5);
xlabel('Frame', 'FontSize', 14);
ylabel('Mean |Z - GroupMeanZ|', 'FontSize', 14);
legend('Neuromast Spread', 'Primordium Spread', 'Inter-Neuromast Spread', 'FontSize', 12);
title('Group Z-Axis Spread Over Time', 'FontSize', 16);
grid on;
savefig(h2, fullfile(output_folder, 'Zspread_groupmean.fig'));
%exportgraphics(h2, fullfile(output_folder, 'Zspread_groupmean.png'), 'Resolution',300);
close(h2);

visualize_xz_scatter_pn(reference, neuromast, inter, other, sequence_length, framesDir)
function_img_to_video(framesDir, 'frame_*.png', video_name, 30, 'mp4', true);
% 
% %% === Save per-cell |Z - groupMeanZ| for Primordium + Neuromast in ONE CSV ===
% num_frames = sequence_length;
% csv_both = fullfile(output_folder, ...
%     sprintf('height_results_apical%d.csv', target_apical_num));
% 
% Tpn = build_abs_distance_table_with_children( ...
%         neuromast_parents0, primordium_parents0, ...
%         all_positions, parent_to_child_map, ...
%         neuromast_z, primordium_z, num_frames, true);  % true => p_/n_ prefixes
% writetable(Tpn, csv_both);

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

function visualize_xz_scatter_pn(primordium, neuromast, inter, other, sequence_length, framesDir)
% X–Z scatter only, with meanZall as 0 reference
% - Plots Primordium (blue), Neuromast (red), Other (gray) as ΔZ = Z - meanZall
% - Draws lines for group mean offsets (ΔZp, ΔZn) and the global plane at 0
% Saves PNGs to: output_folder/direction_figures_xz_apical<target_apical_num>/

    % --------- CONFIG ----------
    idxX = 3;     % x-axis index
    idxZ = 1;     % z-axis index
    imgW = 3000;  % adjust if needed
    yRange = 40;  % plots from -yRange to +yRange
    nFrames = sequence_length;



    colors = {[0 0.45 0.74], [0.85 0.1 0.1], [0.2 0.8 0.2], [0.80 0.80 0.80]};   % Primordium blue, Neuromast red, Inter green, Other gray

    % --------- Extract coords ----------
    [Xp, Zp] = mapToPlane(primordium, nFrames, idxX, idxZ);
    [Xn, Zn] = mapToPlane(neuromast,  nFrames, idxX, idxZ);
    [Xi, Zi] = mapToPlane(inter,      nFrames, idxX, idxZ);
    [Xo, Zo] = mapToPlane(other,      nFrames, idxX, idxZ);

    % Mean Z (global, across P & N) per frame
    meanZp   = mean(Zp, 1, 'omitnan');
    meanZn   = mean(Zn, 1, 'omitnan');
    meanZi   = mean(Zi, 1, 'omitnan');
    meanZall = mean([Zp; Zn], 1, 'omitnan');

    % --------- Convert to ΔZ relative to meanZall (broadcast over rows) ----------
    dZp = Zp - meanZall;         % size: nP x T
    dZn = Zn - meanZall;         % size: nN x T
    dZi = Zi - meanZall;         % size: nN x T
    dZo = Zo - meanZall;         % size: nO x T

    meanZp_rel = meanZp - meanZall;  % ΔZ of Primordium mean
    meanZn_rel = meanZn - meanZall;  % ΔZ of Neuromast mean
    meanZi_rel = meanZi - meanZall;  % ΔZ of Inter mean

    % --------- FIGURE (off-screen) ----------
    hFig = figure('Name','XZ scatter PN (ΔZ)', 'NumberTitle','off', ...
                  'Position',[40 70 800 600], 'Visible','off', 'Renderer','opengl');
    hAx = axes('Parent',hFig);
    xlabel(hAx,'X'); ylabel(hAx,'\DeltaZ (relative to meanZall)');
    % Use normal Y direction for signed offsets; change to 'reverse' if you prefer image-style.
    set(hAx,'YDir','normal'); axis(hAx,'normal'); grid(hAx,'on'); hold(hAx,'on');
    xlim(hAx,[0 imgW]); ylim(hAx,[-yRange yRange]);
    daspect(hAx,[1 0.2 1]);

    % Scatters
    hP = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{1});
    hN = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{2});
    hI = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{3});
    hO = scatter(hAx, nan, nan, 20, 'filled', 'MarkerFaceColor', colors{4});    

    % Mean ΔZ lines (Primordium, Neuromast) and global plane (0)
    lineP = plot(hAx, [0 imgW], [NaN NaN], '-',  'Color',colors{1}, 'LineWidth',1.2);
    lineN = plot(hAx, [0 imgW], [NaN NaN], '-',  'Color',colors{2}, 'LineWidth',1.2);
    lineI = plot(hAx, [0 imgW], [NaN NaN], '-',  'Color',colors{3}, 'LineWidth',1.2);
    lineA = plot(hAx, [0 imgW], [0 0],     '--', 'Color',[0 0 0],   'LineWidth',1.2); % meanZall == 0

    legend(hAx, [hP hN hI hO lineP lineN lineI lineA], ...
           {'Primordium','Neuromast','Inter-Neuromast','Other','Mean \DeltaZ (P)','Mean \DeltaZ (N)','Mean \DeltaZ (I)','Global plane'}, ...
           'Location','southoutside','Orientation','horizontal');

    % --------- LOOP & SAVE ----------
    for t = 1:nFrames
        set(hP,'XData',Xp(:,t),'YData',dZp(:,t));
        set(hN,'XData',Xn(:,t),'YData',dZn(:,t));
        set(hI,'XData',Xi(:,t),'YData',dZi(:,t));
        set(hO,'XData',Xo(:,t),'YData',dZo(:,t));

        set(lineP, 'YData', [meanZp_rel(t) meanZp_rel(t)]);
        set(lineN, 'YData', [meanZn_rel(t) meanZn_rel(t)]);
        set(lineI, 'YData', [meanZi_rel(t) meanZi_rel(t)]);
        % lineA already at 0

        title(hAx, sprintf('Frame %d (x–z, \\DeltaZ to meanZall)', t));

        fr = getframe(hFig);
        imwrite(fr.cdata, fullfile(framesDir, sprintf('frame_%04d.png', t)));
    end
end

% --------- helper ----------
function [X,Y] = mapToPlane(m, nFrames, idxX, idxY)
    k = m.keys(); n = numel(k);
    X = nan(n, nFrames); Y = nan(n, nFrames); keep = false(n,1);
    for i = 1:n
        traj = m(k{i});
        for t = 1:nFrames
            c = traj{t};
            if ~isempty(c) && numel(c) >= max(idxX,idxY)
                X(i,t) = c(idxX);
                Y(i,t) = c(idxY);
                keep(i)=true;
            end
        end
    end
    X = X(keep,:); Y = Y(keep,:);
end

function [T, colnames] = build_abs_distance_table_with_children( ...
    neuromast_parents0, primordium_parents0, ...
    all_positions, parent_to_child_map, ...
    neuromast_mean_z, primordium_mean_z, num_frames, use_group_prefix)

    frames = (1:num_frames).';
    T = table(frames, 'VariableNames', {'frame'});

    % Primordium parents first, then Neuromast (order is up to you)
    [Pmat, Pnames] = group_abs_distance_matrix_with_children( ...
        primordium_parents0, all_positions, parent_to_child_map, ...
        primordium_mean_z, num_frames, use_group_prefix, 'p');

    [Nmat, Nnames] = group_abs_distance_matrix_with_children( ...
        neuromast_parents0, all_positions, parent_to_child_map, ...
        neuromast_mean_z, num_frames, use_group_prefix, 'n');

    allMat   = [Pmat, Nmat];
    allNames = [Pnames, Nnames];

    for k = 1:numel(allNames)
        T.(allNames{k}) = allMat(:, k);
    end
    colnames = allNames;
end

function [distMat, names] = group_abs_distance_matrix_with_children( ...
    parent_keys0, all_positions, parent_to_child_map, group_mean_z, ...
    num_frames, use_group_prefix, prefix_char)

    nP      = numel(parent_keys0);
    distMat = NaN(num_frames, nP);
    names   = cell(1, nP);

    usedNames = containers.Map('KeyType','char','ValueType','logical');

    for j = 1:nP
        parent_key = parent_keys0{j};
        s = per_cell_abs_distance_with_children( ...
                parent_key, all_positions, parent_to_child_map, ...
                group_mean_z, num_frames, 1); % coord_index=1 for Z
        distMat(:, j) = s(:);

        num_id = num_id_from_key(parent_key);
        if use_group_prefix
            base = sprintf('%s_%03d', prefix_char, num_id); % 'p_###' or 'n_###'
        else
            base = sprintf('c_%03d', num_id);
        end
        name = base; k2 = 1;
        while isKey(usedNames, name)
            name = sprintf('%s__%d', base, k2); k2 = k2 + 1;
        end
        usedNames(name) = true;
        names{j} = name;
    end
end

function s = per_cell_abs_distance_with_children( ...
    parent_key, all_positions, parent_to_child_map, group_mean_z, num_frames, coord_index)
% Returns 1×T series of |coord(coord_index) - group_mean_z(t)|
% After division: uses the **mean** distance of all available children at frame t.
% Fallback: parent's distance if no child available at t.
% If group_mean_z(t) is NaN or no position exists, returns NaN for that t.

    if nargin < 6, coord_index = 1; end  % default: Z is index 1
    s = NaN(1, num_frames);

    if ~isKey(all_positions, parent_key)
        return;
    end
    parent_traj = all_positions(parent_key);

    % direct children set (filter to those known in all_positions)
    if isKey(parent_to_child_map, parent_key)
        child_keys = parent_to_child_map(parent_key);
        if ischar(child_keys), child_keys = {child_keys}; end
        child_keys = child_keys(isKey(all_positions, child_keys));
    else
        child_keys = {};
    end

    for t = 1:num_frames
        gm = group_mean_z(t);
        if isnan(gm)
            s(t) = NaN; continue;
        end

        % Prefer children if any present at t
        child_d = [];
        for k = 1:numel(child_keys)
            trajC = all_positions(child_keys{k});
            pC = trajC{t};
            if ~isempty(pC)
                val = pC(coord_index);
                if ~isnan(val)
                    child_d(end+1) = abs(val - gm); %#ok<AGROW>
                end
            end
        end

        if ~isempty(child_d)
            s(t) = mean(child_d, 'omitnan');
        else
            % fallback to parent
            p = parent_traj{t};
            if ~isempty(p)
                val = p(coord_index);
                if ~isnan(val)
                    s(t) = abs(val - gm);
                else
                    s(t) = NaN;
                end
            else
                s(t) = NaN;
            end
        end
    end
end

function num_id = num_id_from_key(key)
    if ~isempty(key) && key(1) == 'x'
        num_id = str2double(key(2:end));
    else
        num_id = str2double(key);
    end
end
