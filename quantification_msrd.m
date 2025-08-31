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
target_apical_num = 2;     % which apical boundary to use (from left)
mutant = false;

% Output CSV (per-frame mean per-cell cosine similarities)
if ~exist(output_folder, 'dir'); mkdir(output_folder); end
csv_filename = fullfile(output_folder, 'msrd_results.csv');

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

%% Check if csv file already exists
if isfile(csv_filename)
    fprintf('CSV file "%s" already exists. Loading it instead of recalculating...\n', csv_filename);

    tbl = readtable(csv_filename);  % Read csv file as table
    
    % After loading the csv file, the term 'average' is converted to NaN
    % Find rows where 'neighbor' is NaN (these are the averages)
    average_rows = isnan(tbl.neighbor);
    
    % Initialize map to store the MSRD values
    average_msrd = containers.Map();
    average_tbl = tbl(average_rows, :); % Take the rows for average MSRD
    
    % Iterate through all rows
    for i = 1:height(average_tbl)
        label = ['x', num2str(average_tbl.label(i))]; % Read cell label (convert to x-format)
        msrd_values = table2array(average_tbl(i, 3:end)); % Load the average MSRD sequence
        average_msrd(label) = msrd_values; % Save the values in map
    end
    % Skip MSRD computation below
else
    %% Define parameters for MSRD calculation
    d = 25.0;  % Define average cell size
    neighbor_threshold = 30.0;  % Distance threshold for neighbors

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
    
    %% Check distances and process all cells in first time frame
    result = containers.Map();
    key_list = keys(first_positions); % Find all cells that exist in first time frame (x-format)
    
    for i = 1:length(key_list)
        key_i = key_list{i};
        coord_i = first_positions(key_i);
        if iscell(coord_i)
            coord_i = cell2mat(coord_i); % Position of first cell
        end
    
        for j = 1:length(key_list)
            key_j = key_list{j};
            if strcmp(key_i, key_j) 
                continue;
            end
    
            coord_j = first_positions(key_j);
            if iscell(coord_j)
                coord_j = cell2mat(coord_j); % Position of second cell
            end
    
            distance_first = norm(coord_i - coord_j); % Distance calculation
    
            if distance_first >= neighbor_threshold
                continue; % Check if it's a neighbor
            end
    
            traj_i = all_positions(key_i); % Get all trajectories
            traj_j = all_positions(key_j);

            child_trajs = {}; % Cell array to store trajectories of all children
            child_start_frames = []; % Array to store start frames of all children
            child_exists = false; % Default 
            
            % Check if key_j is a parent of a daughter cell            
            if isKey(parent_to_child_map, key_j)
                child_ids = parent_to_child_map(key_j); % Get child ids
                
                %Iterate through all children
                for c = 1:length(child_ids)
                    child_id = child_ids{c}; % Get id from list (x-format)
                    if isKey(all_positions, child_id)
                        child_traj = all_positions(child_id); % Get the child trajectory
                        for tf_check = 1:length(child_traj) % If the child trajectory is not empty
                            if ~isempty(child_traj{tf_check})
                                child_trajs{end+1} = child_traj; % Store full trajectory
                                child_start_frames(end+1) = tf_check; % Store start frame
                                child_exists = true; % Child is found
                                break;
                            end
                        end
                    end
                end
            end
            
            %% Calculation of MSRD
            rel0 = 0;
            msrd_child_list_all = containers.Map(); % To store msrd_child_list per child
            msrd_list = []; % Reset or define if not previously done
            
            % Basic MSRD
            for tf = 1:length(traj_i)
                pos_i = traj_i{tf};
                pos_j = traj_j{tf};
            
                if ~isempty(pos_i) && ~isempty(pos_j) % Calculate if both exist
                    if iscell(pos_i), pos_i = cell2mat(pos_i); end
                    if iscell(pos_j), pos_j = cell2mat(pos_j); end
        
                    rel = pos_i - pos_j; % Distance
                    if tf == 1
                        rel0 = rel; % Save distance in first time frame
                    end
                    
                    % Calculate difference between current dist and initial dist                  
                    displacement = rel - rel0;
                    msrd = sum(displacement.^2);
                    msrd_list(end+1) = msrd; % Save msrd 
                end
            end
            
            % Child MSRD(s)
            if child_exists % If there's child
                for c = 1:length(child_trajs)
                    child_traj = child_trajs{c}; % Get child trajectory
                    msrd_child_list = [];
            
                    for tf = 1:length(traj_i)
                        pos_i = traj_i{tf}; % Trajectory of the center cell
                        pos_j_child = child_traj{tf}; % Trajectory of the child cell of the neighbor
            
                        if ~isempty(pos_i) && ~isempty(pos_j_child)
                            if iscell(pos_i), pos_i = cell2mat(pos_i); end
                            if iscell(pos_j_child), pos_j_child = cell2mat(pos_j_child); end
            
                            rel = pos_i - pos_j_child; % Current distance
                            displacement = rel - rel0; % Always use the parent cell's rel0 
                            msrd = sum(displacement.^2);
                            msrd_child_list(end+1) = msrd;
                        else
                            msrd_child_list(end+1) = NaN; % When the child is not born yet, add a place holder
                        end
                    end
                    child_id = child_ids{c}; % x-format
                    msrd_child_list_all(child_id) = msrd_child_list; % save msrd list in map
                end
            end
            
            % After all MSRD trajectories are generated, normalize and store results
            if ~isempty(msrd_list)
                msrd0 = msrd_list(1);
                normalized = (msrd_list - msrd0) / (d^2); % Save normalized MSRD
            
                if ~isKey(result, key_i)
                    result(key_i) = containers.Map(); % For the first time, initialize the center cell in map
                end
                submap = result(key_i); 
                submap(key_j) = normalized; % Add the current neighbor msrd trajectory
            
                if child_exists % If the current neighbor has child
                    child_keys = keys(msrd_child_list_all); 
                    for k = 1:length(child_keys)
                        cid = child_keys{k};
                        msrd_c = msrd_child_list_all(cid); % Read child msrd trajectory
                        normalized_child = (msrd_c - msrd0) / (d^2); % Calculate child msrd with shared msrd0
                        submap(cid) = normalized_child; % Save child as another neighbor
                    end
                end
            
                result(key_i) = submap; % Save it back
            end
        end
    end
    
    %% Divided Cells: inherit parent's neighbors and compute child-neighbor MSRD 
    child_keys_added = {};
    
    for i = 1:length(key_list) % Iterate through keys in the first time frame
        parent_key = key_list{i};
    
        % Skip if this parent has no neighbors
        if ~isKey(result, parent_key)
            continue;
        end
    
        % Check if parent has children, skip if there's no children
        if ~isKey(parent_to_child_map, parent_key)
            continue;
        end
    
        % Get parent's neighbors
        parent_neighbors = result(parent_key);
        neighbor_keys = keys(parent_neighbors);
    
        % Get children of the parent
        % Collect all descendants of a parent recursively
        child_list = {};  % Initialize list
        
        stack = {};
        if isKey(parent_to_child_map, parent_key)
            stack = parent_to_child_map(parent_key);
        end
        
        while ~isempty(stack)
            current = stack{end};
            stack(end) = [];  % Pop
        
            child_list{end+1} = current;
        
            if isKey(parent_to_child_map, current)
                children_nodes = parent_to_child_map(current);
                stack = [stack, children_nodes];  % Add children to stack
            end
        end
    
        for c = 1:length(child_list)
            child_key = child_list{c};
            traj_child = all_positions(child_key);
    
            % Initialize child result map
            result(child_key) = containers.Map();
            child_result = result(child_key);
    
            for j = 1:length(neighbor_keys)
                neighbor_key = neighbor_keys{j};
                traj_neighbor = all_positions(neighbor_key);
                % Get parent's rel0 (first rel vector)
                rel0 = [];

                % Find earliest ancestor with position for parent
                [parent_ancestor_key, pos_parent_0] = find_ancestor_with_position(parent_key, all_positions, children);
                % Find earliest ancestor with position for neighbor
                [neighbor_ancestor_key, pos_neighbor_0] = find_ancestor_with_position(neighbor_key, all_positions, children);
                
                % Skip if either is invalid
                if isempty(pos_parent_0) || isempty(pos_neighbor_0)
                    continue;
                end
                
                % Convert to numeric if needed
                if iscell(pos_parent_0), pos_parent_0 = cell2mat(pos_parent_0); end
                if iscell(pos_neighbor_0), pos_neighbor_0 = cell2mat(pos_neighbor_0); end
                
                rel0 = pos_parent_0 - pos_neighbor_0;
                
                msrd_list = [];
                for tf = 1:sequence_length
                    pos_child = traj_child{tf};
                    pos_neighbor = traj_neighbor{tf};
                
                    if ~isempty(pos_child) && ~isempty(pos_neighbor)
                        if iscell(pos_child), pos_child = cell2mat(pos_child); end
                        if iscell(pos_neighbor), pos_neighbor = cell2mat(pos_neighbor); end
                
                        rel = pos_child - pos_neighbor;
                        displacement = rel - rel0;
                        msrd = sum(displacement.^2);
                        msrd_list(end+1) = msrd;
                    else
                        msrd_list(end+1) = NaN;  % Placeholder for missing data
                    end
                end
    
                % Normalize only if there's at least one non-NaN value
                if any(~isnan(msrd_list))
                    msrd0 = msrd_list(1);
                    normalized = (msrd_list - 0) / (d^2); % Assume MSRD(0) is always 0
                    child_result(neighbor_key) = normalized;
                end
            end
    
            result(child_key) = child_result;
            child_keys_added{end+1} = child_key;
        end
    end
    
    %% Compute average MSRD using full descendant lineage
    average_msrd = containers.Map();
    max_time = 0;
    
    % Get max MSRD time length
    keys_result = keys(result);
    for i = 1:length(keys_result)
        neighbors = result(keys_result{i});
        neigh_keys = keys(neighbors); % All neighbors (including childs) in result map
        for j = 1:length(neighbors)    
            neigh_key = neigh_keys{j};
            msrd_list = neighbors(neigh_key); % MSRD list of all neighbors
            max_time = max(max_time, length(msrd_list));
        end
    end
    
    % Determine if cell exists at t=0
    cell_exists_t0 = containers.Map();
    all_keys = keys(all_positions);
    for i = 1:length(all_keys)
        key = all_keys{i};
        traj = all_positions(key);
        cell_exists_t0(key) = ~isempty(traj{1}); % Keep only cells in time frame 0
    end
    
    % Compute averaged MSRD with descendant inheritance
    for i = 1:length(keys_result) % All keys in result map
        key = keys_result{i};
        if ~cell_exists_t0(key)
            continue;  % Only calculate average for cells that existed at t=0
        end
    
        neighbors = result(key); % Neighbors dict
        neigh_keys = keys(neighbors); % All neighbor keys
    
        % Find when this cell divides (i.e., first time any child appears)
        divide_frame = sequence_length;
        if isKey(parent_to_child_map, key)
            children_nodes1 = parent_to_child_map(key);
            for j = 1:length(children_nodes1)
                child_traj = all_positions(children_nodes1{j});
                for tf = 1:length(child_traj)
                    if ~isempty(child_traj{tf})
                        divide_frame = min(divide_frame, tf);
                        break;
                    end
                end
            end
        end

        if divide_frame == sequence_length % This means there's no division happening
            divide_frame = sequence_length + 1;
        end
        % Compute pre-division average from this cell's neighbors
        mat_pre = NaN(length(neigh_keys), divide_frame - 1); % Initialize empty dict
        for j = 1:length(neigh_keys)
            msrd_list = neighbors(neigh_keys{j});
            n = min(length(msrd_list), divide_frame - 1); % Assign neighbor msrd values to dict
            mat_pre(j,1:n) = msrd_list(1:n);
        end
        pre_avg = mean(mat_pre, 1, 'omitnan'); % Calculate average
    
        % Recursively collect all descendant MSRD averages
        descendants = collect_descendants(key, parent_to_child_map); % Find all children or grand-children ids
        curves = [];
        for j = 1:length(descendants) % All children
            desc_key = descendants{j}; 
            if isKey(result, desc_key) % Find msrd of each child from result dict
                neigh_map = result(desc_key); % Load neighbors
                neigh_keys = keys(neigh_map); 
                mat = NaN(length(neigh_keys), max_time); % Matrix of neighbor number x total length
                for k = 1:length(neigh_keys)
                    msrd_list = neigh_map(neigh_keys{k}); % Load msrd list
                    mat(k,1:length(msrd_list)) = msrd_list; % Assign msrd list to matrix 
                end
                curves(end+1, :) = mean(mat, 1, 'omitnan'); % Calculate mean value, num neighbor x total length
            end
        end
    
        if isempty(curves)
            final_avg = pre_avg;
        else
            post_avg = mean(curves, 1, 'omitnan'); % Average all children
            final_avg = post_avg;  % Start from descendants' average
            final_avg(1:length(pre_avg)) = pre_avg;  % Overwrite early time with parent's values
        end
    
        average_msrd(key) = final_avg;
    end
    
    %% Save to CSV
    fid = fopen(csv_filename, 'w');
    
    % Write header
    fprintf(fid, 'label,neighbor');
    for t = 0:max_time-1
        fprintf(fid, ',msrd_t%d', t);
    end
    fprintf(fid, '\n');
    
    % Sorted keys
    keys_all = keys(result);
    label_nums = zeros(1, length(keys_all));
    for i = 1:length(keys_all)
        label_nums(i) = str2double(erase(keys_all{i}, 'x')); % x-format to number
    end
    [~, sort_idx] = sort(label_nums);
    keys_sorted = keys_all(sort_idx);
    
    % Write pairwise MSRD sorted
    for i = 1:length(keys_sorted)
        key = keys_sorted{i};
        neighbors = result(key); % Get neighbor dict
        neigh_keys = keys(neighbors);
        % Sort neighbors too
        neigh_nums = zeros(1, length(neigh_keys));
        for j = 1:length(neigh_keys)
            neigh_nums(j) = str2double(erase(neigh_keys{j}, 'x')); % x-format to number
        end
        [~, neigh_sort_idx] = sort(neigh_nums);
        neigh_sorted = neigh_keys(neigh_sort_idx);
    
        for j = 1:length(neigh_sorted)
            neigh_key = neigh_sorted{j};
            msrd_list = neighbors(neigh_key); % Get neighbor msrd list
    
            label_i = erase(key, 'x');
            label_j = erase(neigh_key, 'x');
    
            fprintf(fid, '%s,%s', label_i, label_j); % Save center and neighbor
            padded = [msrd_list, NaN(1, max_time - length(msrd_list))]; % Add place holder when a cell is died
            fprintf(fid, ',%.6f', padded);
            fprintf(fid, '\n');
        end
    end
    
    % Write average MSRD sorted
    keys_avg = keys(average_msrd);
    avg_nums = zeros(1, length(keys_avg));
    for i = 1:length(keys_avg)
        avg_nums(i) = str2double(erase(keys_avg{i}, 'x'));
    end
    [~, avg_sort_idx] = sort(avg_nums);
    keys_avg_sorted = keys_avg(avg_sort_idx);
    
    for i = 1:length(keys_avg_sorted)
        key = keys_avg_sorted{i};
        avg_list = average_msrd(key);
        padded = [avg_list, NaN(1, max_time - length(avg_list))];
    
        label_i = erase(key, 'x');
        fprintf(fid, '%s,average', label_i);
        fprintf(fid, ',%.6f', padded);
        fprintf(fid, '\n');
    end
    
    fclose(fid);
    fprintf('Saved MSRD results to %s\n', csv_filename);

end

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
        coords = load(file_path);                % columns: [z y x] (or similar)
        coordinates_list{end+1} = coords(i,3);  % keep user's original indexing behavior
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

%% Load group msrd from table
[nm_mat, nm_labels, nm_T] = collect_group_curves(neuromast,  average_msrd);
[pr_mat, pr_labels, pr_T] = collect_group_curves(reference, average_msrd);

% Determine common timeline
Tmax = max([nm_T, pr_T, 0]);  % handle empty safely
t = 1:Tmax;

% Compute NaN-robust per-frame group means
nm_mean = [];
pr_mean = [];
if ~isempty(nm_mat)
    nm_mean = mean(nm_mat, 1, 'omitnan');
end
if ~isempty(pr_mat)
    pr_mean = mean(pr_mat, 1, 'omitnan');
end

% Plot both (only those that exist)
figure('Name','Group average MSRD: neuromast vs primordium');
hold on; grid on;
plotted = false;

if ~isempty(nm_mean)
    plot(t, nm_mean, '-', 'LineWidth', 2, 'DisplayName', sprintf('Neuromast (n=%d)', size(nm_mat,1)));
    plotted = true;
end
if ~isempty(pr_mean)
    plot(t, pr_mean, '-', 'LineWidth', 2, 'DisplayName', sprintf('Primordium (n=%d)', size(pr_mat,1)));
    plotted = true;
end

if ~plotted
    warning('No group curves available to plot (check that average_msrd has entries for these labels).');
end

xlabel('Time frame');
ylabel('Normalized average MSRD');
title('Group-averaged MSRD over time');
legend('Location','best');
hold off;
savefig(fullfile(output_folder, 'msrd.fig'));
%exportgraphics(gcf, fullfile(output_folder,'msrd.png'), 'Resolution', 300);

% Recursive function to find earliest ancestor with valid position at t = 0
function [valid_key, pos] = find_ancestor_with_position(cell_key, all_positions, children)
    while true
        % If cell id not exist, skip
        if ~isKey(all_positions, cell_key)
            valid_key = '';
            pos = [];
            return;
        end
        
        % If cell exists in first time frame, return it self
        traj = all_positions(cell_key);
        if ~isempty(traj{1})
            valid_key = cell_key;
            pos = traj{1};
            return;
        end

        % If cell is not a child, but still doesn't exist in first time
        % frame, skip
        if ~isfield(children, cell_key)
            valid_key = '';
            pos = [];
            return;
        end
        
        % Get parent cell if the cell is a child
        parent_id = children.(cell_key).ParentID;
        cell_key = ['x', num2str(parent_id)];
    end
end

% Helper: get all descendants recursively
function all_descendants = collect_descendants(cell_key, parent_to_child_map)
    all_descendants = {};
    if isKey(parent_to_child_map, cell_key)
        children = parent_to_child_map(cell_key);
        for i = 1:length(children)
            child = children{i};
            all_descendants{end+1} = child;
            descendants_of_child = collect_descendants(child, parent_to_child_map);
            all_descendants = [all_descendants, descendants_of_child];
        end
    end
end

function [mat, labels_used, maxT] = collect_group_curves(group_map, average_msrd)
    klist = keys(group_map);
    curves = {};
    maxT = 0;
    labels_used = {};
    for i = 1:numel(klist)
        key = klist{i};              % e.g., 'x123'
        if isKey(average_msrd, key)
            v = average_msrd(key);
            % ensure row vector double
            v = double(v(:))';       
            curves{end+1} = v; %#ok<AGROW>
            labels_used{end+1} = key; %#ok<AGROW>
            maxT = max(maxT, numel(v));
        end
    end
    if isempty(curves)
        mat = [];
        return;
    end
    % Pad with NaNs to maxT
    mat = NaN(numel(curves), maxT);
    for r = 1:numel(curves)
        v = curves{r};
        mat(r,1:numel(v)) = v;
    end
end