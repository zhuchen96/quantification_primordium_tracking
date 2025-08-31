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
target_apical_num = 2;      % which apical boundary to use (from left)
mutant = false;

% Output CSV (per-frame mean per-cell cosine similarities) 
if ~exist(output_folder, 'dir'); mkdir(output_folder); end
csv_filename = fullfile(output_folder, 'velocity_results.csv');

%% === Load mitosis information ===
jsonText = fileread(fullfile(current_sequence, 'mitosis_info.json'));
dataStruct = jsondecode(jsonText);

%% Load displacement CSV
disp_csv = fullfile(current_sequence, 'muscle_cells_displacement_summary.csv');
if isfile(disp_csv)
    displacement = readtable(disp_csv);
else
    warning('Displacement CSV not found. Using zeros (no correction).');
    displacement = table( ...
        zeros(sequence_length-1,1), ...
        zeros(sequence_length-1,1), ...
        zeros(sequence_length-1,1), ...
        'VariableNames', {'Avg_X_Displacement','Avg_Y_Displacement','Avg_Z_Displacement'} ...
    );
end

%% === Build child-parent pairs (x-format ids) ===
children = dataStruct.Children;
childIDs = fieldnames(children);
% Initialize a cell array for child-parent relationship
child_parent_pairs = cell(length(childIDs), 2);  % {ChildID, ParentID}
for i = 1:length(childIDs)
    child_id = childIDs{i};
    parent_id = children.(child_id).ParentID; % Get the corresponding parent id (number)
    child_parent_pairs{i,1} = str2double(child_id(2:end));  % Convert to numeric (number)
    child_parent_pairs{i,2} = parent_id;
end

%% === Parent -> list of children (x-format) ===
parent_to_child_map = containers.Map();
for i = 1:size(child_parent_pairs, 1)
    child_id  = ['x', num2str(child_parent_pairs{i,1})]; % Number to x-format
    parent_id = ['x', num2str(child_parent_pairs{i,2})];

    if isKey(parent_to_child_map, parent_id) % Check if parent key is already saved
        lst = parent_to_child_map(parent_id); % Read the parent's child list
        lst{end+1} = child_id; % Add child
        parent_to_child_map(parent_id) = lst; % Save the list
    else
        parent_to_child_map(parent_id) = {child_id}; % New parent
    end
end


%% === Load cell coordinates ===
jsonText = fileread(fullfile(current_sequence, 'cell_information.json'));
dataStruct = jsondecode(jsonText);
data = dataStruct.cell_information;

%% Prepare cell coordinates list
cellIDs = fieldnames(data); % x-format
all_positions = containers.Map(); % Initialize coordinates map
for i = 1:length(cellIDs)
    all_positions(cellIDs{i}) = cell(1, sequence_length); % Pre-allocate with None (empty)
end

for tf = 0:sequence_length-1
    tf_str = ['x', num2str(tf)]; % Convert timeframe index to x-format
    for i = 1:length(cellIDs)
        cell_id = cellIDs{i};
        pos_list = all_positions(cell_id);  % Get the saved cell coordinate list
        if isfield(data.(cell_id), tf_str)
            pos_list{tf+1} = data.(cell_id).(tf_str).centroid; % Get coordinates from file
        end
        all_positions(cell_id) = pos_list; % Assign it back
    end
end

%% === Cells present at first time frame ===
first_positions = containers.Map();
keys_all = keys(all_positions); % x-format
for i = 1:length(keys_all)
    key = keys_all{i};
    traj = all_positions(key);
    if ~isempty(traj{1}) % If the cell doesn't exist in first time frame, skip
        first_positions(key) = traj{1}; % If it exists, we save it's initial position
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

%% === Handle divisions: replace parent tracks by merged parent/child for all groups ===
neuromast  = replace_parents_with_children(neuromast,  all_positions, parent_to_child_map, sequence_length);

% --- Define reference as the 20 rightmost cells by X at t=1 ---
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

%% === Handle divisions: replace parent tracks by merged parent/child for all groups ===
reference  = replace_parents_with_children(reference,  all_positions, parent_to_child_map, sequence_length);

%% === Save CSVs: per-cell ratio to reference speed (abs and x) ===
frames_vel = (1:sequence_length-1).';   % ratios are defined between t and t+1

% Output file paths
ratio_csv_filename  = fullfile(output_folder, 'velocity_results.csv');
ratiox_csv_filename = fullfile(output_folder, 'velocity_x_results.csv');

% List of cells that exist at the first frame
cell_keys0 = keys(first_positions);   % e.g., {'x12','x37',...}
cell_keys0 = cell_keys0(:)';          % row vector
nCells0 = numel(cell_keys0);

% First compute the reference mean velocities per frame
[mean_abs_ref, mean_x_ref] = mean_reference_speed_per_frame(reference, sequence_length-1, displacement);

% Allocate
ratioMat  = NaN(sequence_length-1, nCells0);   
ratioXMat = NaN(sequence_length-1, nCells0);   

% For each cell, compute per-frame velocities, then convert to ratios
for j = 1:nCells0
    parent_key = cell_keys0{j};
    [v_series, vx_series] = per_cell_velocity_series_with_children( ...
        parent_key, all_positions, parent_to_child_map, sequence_length, displacement);

    for t = 1:(sequence_length-1)
        if ~isnan(mean_abs_ref(t)) && mean_abs_ref(t) ~= 0 && ~isnan(v_series(t))
            ratioMat(t, j) = v_series(t) / mean_abs_ref(t);
        end
        if ~isnan(mean_x_ref(t)) && mean_x_ref(t) ~= 0 && ~isnan(vx_series(t))
            ratioXMat(t, j) = vx_series(t) / mean_x_ref(t);
        end
    end
end

% Build wide tables: one column per cell (named c_<index>)
T_ratio  = table(frames_vel, 'VariableNames', {'frame'});
T_ratiox = table(frames_vel, 'VariableNames', {'frame'});

for j = 1:nCells0
    % extract numeric id for a clean variable name
    num_id = str2double(parent_key_from_key(cell_keys0{j}));
    varname = sprintf('c_%03d', num_id);  % e.g., c_012
    T_ratio.(varname)  = ratioMat(:,  j);
    T_ratiox.(varname) = ratioXMat(:, j);
end

% Save CSVs
writetable(T_ratio,  ratio_csv_filename);
writetable(T_ratiox, ratiox_csv_filename);

%% === Compute Velocity ===
num_frames = sequence_length-1;

%% === Ratios to reference speed (abs and x) and plots ===

% Ratio series for each group (average across cells per frame)
%    Primordium here = reference group
ratio_abs_pri = group_speed_ratio_vs_reference(reference, mean_abs_ref, num_frames, displacement, true);
ratio_abs_neu = group_speed_ratio_vs_reference(neuromast,  mean_abs_ref, num_frames, displacement, true);

ratio_x_pri   = group_speed_ratio_vs_reference(reference, mean_x_ref,   num_frames, displacement, false);
ratio_x_neu   = group_speed_ratio_vs_reference(neuromast,  mean_x_ref,   num_frames, displacement, false);

% Optional smoothing
smooth_window = 10;
ratio_abs_pri = movmean(ratio_abs_pri, smooth_window, 'omitnan');
ratio_abs_neu = movmean(ratio_abs_neu, smooth_window, 'omitnan');
ratio_x_pri   = movmean(ratio_x_pri,   smooth_window, 'omitnan');
ratio_x_neu   = movmean(ratio_x_neu,   smooth_window, 'omitnan');

% Plot: ABS speed ratio (group / reference) over time
% Plot: ABS speed ratio (group / reference) over time
h1 = figure('Visible','on');   % or 'off' if不需要显示
plot(1:num_frames, ratio_abs_pri, 'g', 'LineWidth', 1.5); hold on;
plot(1:num_frames, ratio_abs_neu, 'r', 'LineWidth', 1.5);
yline(1, '--k');
xlabel('Frame', 'FontSize', 14);
ylabel('Mean ratio to reference abs speed', 'FontSize', 14);
legend('Primordium', 'Neuromast', 'Location', 'SouthWest', 'FontSize', 12);
title('Relative Absolute Speed vs Reference (Per-Frame Mean Ratio)', 'FontSize', 16);
grid on;

savefig(h1, fullfile(output_folder, 'velocity_abs.fig'));                         % 可编辑
%exportgraphics(h1, fullfile(output_folder, 'velocity_abs.png'), 'Resolution',300);% 静态图
close(h1);

% Plot: X-velocity ratio (group / reference) over time
h2 = figure('Visible','on');
plot(1:num_frames, ratio_x_pri, 'g', 'LineWidth', 1.5); hold on;
plot(1:num_frames, ratio_x_neu, 'r', 'LineWidth', 1.5);
yline(1, '--k');
xlabel('Frame', 'FontSize', 14);
ylabel('Mean ratio to reference x-velocity', 'FontSize', 14);
legend('Primordium', 'Neuromast', 'Location', 'SouthWest', 'FontSize', 12);
title('Relative X-Velocity vs Reference (Per-Frame Mean Ratio)', 'FontSize', 16);
grid on;

savefig(h2, fullfile(output_folder, 'velocity_x_direction.fig'));
%exportgraphics(h2, fullfile(output_folder, 'velocity_x_direction.png'), 'Resolution',300);
close(h2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                               FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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

function [v_series, vx_series] = per_cell_velocity_series_with_children(parent_key, all_positions, parent_to_child_map, num_frames, displacement)
    v_series  = NaN(num_frames-1, 1);
    vx_series = NaN(num_frames-1, 1);

    x_displacement = displacement.Avg_X_Displacement;
    y_displacement = displacement.Avg_Y_Displacement;
    z_displacement = displacement.Avg_Z_Displacement;

    if ~isKey(all_positions, parent_key)
        return;
    end

    parent_traj = all_positions(parent_key);

    % Direct children of this parent
    if isKey(parent_to_child_map, parent_key)
        child_keys = parent_to_child_map(parent_key);
        if ischar(child_keys), child_keys = {child_keys}; end
        child_keys = child_keys(isKey(all_positions, child_keys));
    else
        child_keys = {};
    end

    for t = 1:(num_frames-1)
        % Parent step at frame t
        pv = []; px = [];
        if t <= numel(parent_traj) && (t+1) <= numel(parent_traj)
            p1 = parent_traj{t}; p2 = parent_traj{t+1};
            if ~isempty(p1) && ~isempty(p2) && all(~isnan(p1)) && all(~isnan(p2))
                if t > 1
                    current_displacement = [z_displacement(t-1), y_displacement(t-1), x_displacement(t-1)];
                    p1 = p1 - current_displacement';
                    p2 = p2 - current_displacement'; 
                end 
                d = p2 - p1;
                pv = norm(d);
                px = d(1);
            end
        end

        % Children steps at frame t (if any exist at this frame)
        child_vs = []; child_vxs = [];
        for k = 1:numel(child_keys)
            traj = all_positions(child_keys{k});
            if t <= numel(traj) && (t+1) <= numel(traj)
                c1 = traj{t}; c2 = traj{t+1};
                if ~isempty(c1) && ~isempty(c2) && all(~isnan(c1)) && all(~isnan(c2))
                    if t > 1
                        current_displacement = [z_displacement(t-1), y_displacement(t-1), x_displacement(t-1)];
                        next_displacement = [z_displacement(t), y_displacement(t), x_displacement(t)];
                        c1 = c1 - current_displacement';
                        c2 = c2 - next_displacement'; 
                    end 
                    cd = c2 - c1;
                    child_vs(end+1)  = norm(cd); 
                    child_vxs(end+1) = cd(1);    
                end
            end
        end

        % Rule: use children if any child step exists at this frame; otherwise use parent
        if ~isempty(child_vs)
            v_series(t)  = mean(child_vs);
            vx_series(t) = mean(child_vxs);
        elseif ~isempty(pv)
            v_series(t)  = pv;
            vx_series(t) = px;
        else
            v_series(t)  = NaN;
            vx_series(t) = NaN;
        end
    end
end

function id_str = parent_key_from_key(xkey)
    % xkey like 'x123' -> '123'; robust if already numeric-ish
    if ischar(xkey) || isstring(xkey)
        xkey = char(xkey);
        tok = regexp(xkey, '\d+', 'match');
        if ~isempty(tok)
            id_str = tok{1};
            return;
        end
    end
    id_str = '0';
end

function [mean_abs_ref, mean_x_ref] = mean_reference_speed_per_frame(reference, num_frames, displacement)
    % Mean reference speed per frame (abs and x), displacement-corrected
    x_disp = displacement.Avg_X_Displacement;
    y_disp = displacement.Avg_Y_Displacement;
    z_disp = displacement.Avg_Z_Displacement;

    keys_r = reference.keys();
    mean_abs_ref = NaN(1, num_frames);
    mean_x_ref   = NaN(1, num_frames);

    for t = 1:num_frames
        abs_list = [];
        x_list   = [];
        for i = 1:numel(keys_r)
            traj = reference(keys_r{i});
            if t+1 <= numel(traj)
                p1 = traj{t}; p2 = traj{t+1};
                if ~isempty(p1) && ~isempty(p2)
                    if t > 1
                        curr_disp = [z_disp(t-1), y_disp(t-1), x_disp(t-1)];
                        next_disp = [z_disp(t), y_disp(t), x_disp(t)];
                        p1 = p1 - curr_disp'; p2 = p2 - next_disp';
                    end
                    d  = p2 - p1;
                    abs_list(end+1) = norm(d);
                    x_list(end+1)   = d(3);    
                end
            end
        end
        if ~isempty(abs_list), mean_abs_ref(t) = mean(abs_list); end
        if ~isempty(x_list),   mean_x_ref(t)   = mean(x_list);   end
    end
end

function ratio_mean = group_speed_ratio_vs_reference(group_dict, ref_mean_series, num_frames, displacement, mode_abs)
% For each frame:
%   - compute each cell’s speed (abs or x) with displacement correction
%   - divide by reference mean speed at that frame
%   - average ratios over cells
% mode_abs = true  -> use absolute speed
%          = false -> use x-component speed

    x_disp = displacement.Avg_X_Displacement;
    y_disp = displacement.Avg_Y_Displacement;
    z_disp = displacement.Avg_Z_Displacement;

    keys_g = group_dict.keys();
    ratio_mean = NaN(1, num_frames);

    for t = 1:num_frames
        ref_val = ref_mean_series(t);
        if isnan(ref_val) || ref_val == 0
            ratio_mean(t) = NaN;
            continue;
        end
        ratios = [];
        for i = 1:numel(keys_g)
            traj = group_dict(keys_g{i});
            if t+1 <= numel(traj)
                p1 = traj{t}; p2 = traj{t+1};
                if ~isempty(p1) && ~isempty(p2)
                    if t > 1
                        curr_disp = [z_disp(t-1), y_disp(t-1), x_disp(t-1)];
                        next_disp = [z_disp(t), y_disp(t), x_disp(t)];
                        p1 = p1 - curr_disp'; p2 = p2 - next_disp';
                    end
                    d  = p2 - p1;
                    val = mode_abs * norm(d) + (~mode_abs) * d(3);  % abs or x
                    ratios(end+1) = val / ref_val;
                end
            end
        end
        if ~isempty(ratios)
            ratio_mean(t) = mean(ratios);
        end
    end
end