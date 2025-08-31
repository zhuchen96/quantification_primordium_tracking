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
csv_filename = fullfile(output_folder, 'direction_results.csv');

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

%% === Handle divisions: replace parent tracks by merged parent/child for all groups ===
neuromast  = replace_parents_with_children(neuromast,  all_positions, parent_to_child_map, sequence_length);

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

%% === Handle divisions: replace parent tracks by merged parent/child for all groups ===
reference  = replace_parents_with_children(reference,  all_positions, parent_to_child_map, sequence_length);

%% === Compute REFERENCE mean direction (per frame) ===
num_frames = sequence_length - 1;
ref_dir = compute_mean_direction_for_group(reference, num_frames);

%% === Save CSV: per-cell cosine to reference over time (with child-averaging after division) ===
frames = (1:num_frames).';

% List of cells that exist at the first frame
cell_keys0 = keys(first_positions);   % e.g., {'x12','x37',...}
cell_keys0 = cell_keys0(:)';          % row vector
nCells0 = numel(cell_keys0);

% Compute the per-frame cosine series for each t=0 cell
cosMat = NaN(num_frames, nCells0);

for j = 1:nCells0
    parent_key = cell_keys0{j};
    cosMat(:, j) = per_cell_cosine_series_with_children( ...
        parent_key, all_positions, parent_to_child_map, ref_dir, num_frames);
end

% Build a wide table: one column per cell (named c_<index>)
T = table(frames, 'VariableNames', {'frame'});
for j = 1:nCells0
    % extract numeric id for a clean variable name
    num_id = str2double(parent_key_from_key(cell_keys0{j}));
    varname = sprintf('c_%03d', num_id);  % e.g., c_012
    T.(varname) = cosMat(:, j);
end

writetable(T, csv_filename);

%% === Per-cell cosine to reference, averaged across cells (per frame) ===
sim_pri = compute_mean_cosine_similarity(reference, ref_dir, num_frames);
sim_neu = compute_mean_cosine_similarity(neuromast,  ref_dir, num_frames);

% Optional smoothing of curves
smooth_window = 10;
sim_pri = movmean(sim_pri, smooth_window, 'omitnan');
sim_neu = movmean(sim_neu, smooth_window, 'omitnan');

%% === Plot ===
h1 = figure('Visible','on');
plot(1:num_frames, sim_pri, 'g', 'LineWidth', 1.5); hold on;
plot(1:num_frames, sim_neu, 'r', 'LineWidth', 1.5);
yline(1, '--k'); yline(0, '--k'); yline(-1, '--k');
xlabel('Frame', 'FontSize', 14);
ylabel('Mean per-cell cosine to Reference', 'FontSize', 14);
ylim([-1, 1]);
legend('Primordium', 'Neuromast', ...
       'Location', 'SouthWest', 'FontSize', 12);
title('Per-Cell Cosine Similarity to Reference (Averaged per Frame)', 'FontSize', 16);
grid on;
savefig(h1, fullfile(output_folder, 'direction_cosine_similarity.fig'));
%exportgraphics(h1, fullfile(output_folder, 'direction_cosine_similarity.png'), 'Resolution',300);
close(h1);


%% === Std of per-cell cosine to Reference (per frame) ===
std_pri = compute_std_cosine_similarity(reference, ref_dir, num_frames);
std_neu = compute_std_cosine_similarity(neuromast,  ref_dir, num_frames);

% Optional smoothing (match your mean curves)
std_pri = movmean(std_pri, smooth_window, 'omitnan');
std_neu = movmean(std_neu, smooth_window, 'omitnan');

%% === Plot STD ===
h2 = figure('Visible','on');
plot(1:num_frames, std_pri, 'g', 'LineWidth', 1.5); hold on;
plot(1:num_frames, std_neu, 'r', 'LineWidth', 1.5);
yline(0, '--k');
xlabel('Frame', 'FontSize', 14);
ylabel('Std of cosine similarity to reference', 'FontSize', 14);
ylim([0, 1]);  % cosine similarity std is in [0, 1] ideally
legend('Primordium', 'Neuromast', ...
       'Location', 'NorthWest', 'FontSize', 12);
title('Std of cosine similarity', 'FontSize', 16);
grid on;
savefig(h2, fullfile(output_folder, 'direction_std.fig'));
%exportgraphics(h2, fullfile(output_folder, 'direction_std.png'), 'Resolution',300);
close(h2);


%% === CV of per-cell cosine to Reference (per frame) ===
cv_pri = compute_cv_cosine_similarity(reference, ref_dir, num_frames);
cv_neu = compute_cv_cosine_similarity(neuromast,  ref_dir, num_frames);

% Optional smoothing to match other curves
cv_pri = movmean(cv_pri, smooth_window, 'omitnan');
cv_neu = movmean(cv_neu, smooth_window, 'omitnan');

%% === Plot CV ===
h3 = figure('Visible','on');
plot(1:num_frames, cv_pri, 'g', 'LineWidth', 1.5); hold on;
plot(1:num_frames, cv_neu, 'r', 'LineWidth', 1.5);
yline(0, '--k');
xlabel('Frame', 'FontSize', 14);
ylabel('CV (std / |mean|) of cosine similarity to reference', 'FontSize', 14);
legend('Primordium', 'Neuromast', ...
       'Location', 'NorthWest', 'FontSize', 12);
title('CV of cosine similarity', 'FontSize', 16);
grid on;
savefig(h3, fullfile(output_folder, 'direction_cv.fig'));
%exportgraphics(h3, fullfile(output_folder, 'direction_cv.png'), 'Resolution',300);
close(h3);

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

%% For each frame t, compute cosine between each cell's direction and ref_dir(:,t), then average across cells. Returns 1 x num_frames.
function mean_cos = compute_mean_cosine_similarity(group_dict, ref_dir, num_frames)
    keys_g = keys(group_dict);
    mean_cos = NaN(1, num_frames);
    for t = 1:num_frames
        r = ref_dir(:, t);
        if any(isnan(r)) || norm(r) == 0
            mean_cos(t) = NaN; continue;
        end
        sims = [];
        for i = 1:numel(keys_g)
            traj = group_dict(keys_g{i});
            p1 = traj{t}; p2 = traj{t+1};
            if ~isempty(p1) && ~isempty(p2)
                v = p2 - p1;
                nv = norm(v);
                if nv > 0
                    sims(end+1) = dot(v, r) / nv;
                end
            end
        end
        if ~isempty(sims)
            mean_cos(t) = mean(sims);
        else
            mean_cos(t) = NaN;
        end
    end
end

function s = per_cell_cosine_series_with_children(parent_key, all_positions, parent_to_child_map, ref_dir, num_frames)
    % Returns 1 x num_frames cosine-to-reference for a given t=0 parent.
    % Before division: uses the parent's own step.
    % After division: uses the mean cosine of all available children at that frame.
    % If neither parent nor any child has a valid step at frame t, returns NaN.

    s = NaN(1, num_frames);

    % Parent trajectory
    if ~isKey(all_positions, parent_key)
        return;
    end
    parent_traj = all_positions(parent_key);

    % Children (direct) of this parent
    if isKey(parent_to_child_map, parent_key)
        child_keys = parent_to_child_map(parent_key);
        if ischar(child_keys), child_keys = {child_keys}; end
        % keep only children that exist in all_positions
        child_keys = child_keys(isKey(all_positions, child_keys));
    else
        child_keys = {};
    end

    for t = 1:num_frames
        r = ref_dir(:, t);
        if any(isnan(r)) || norm(r) == 0
            s(t) = NaN; continue;
        end

        % Gather children cosines if any child has a valid step at this frame
        child_sims = [];
        for k = 1:numel(child_keys)
            trajC = all_positions(child_keys{k});
            p1c = trajC{t}; p2c = trajC{t+1};
            if ~isempty(p1c) && ~isempty(p2c)
                vc = p2c - p1c;
                nvc = norm(vc);
                if nvc > 0
                    child_sims(end+1) = dot(vc, r) / nvc; 
                end
            end
        end

        if ~isempty(child_sims)
            % After division: average similarity of all available children
            s(t) = mean(child_sims);
        else
            % Before division (or no children with steps at this frame): use the parent
            p1 = parent_traj{t}; p2 = parent_traj{t+1};
            if ~isempty(p1) && ~isempty(p2)
                v = p2 - p1;
                nv = norm(v);
                if nv > 0
                    s(t) = dot(v, r) / nv;
                end
            else
                s(t) = NaN;
            end
        end
    end
end

%% Change key format like 'x123' -> '123'; robust if already numeric
function id_str = parent_key_from_key(xkey)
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

function std_cos = compute_std_cosine_similarity(group_dict, ref_dir, num_frames)
    keys_g  = keys(group_dict);
    std_cos = NaN(1, num_frames);
    for t = 1:num_frames
        r = ref_dir(:, t);
        if any(isnan(r)) || norm(r) == 0
            std_cos(t) = NaN; 
            continue;
        end
        sims = [];
        for i = 1:numel(keys_g)
            traj = group_dict(keys_g{i});
            if numel(traj) < t+1, continue; end
            p1 = traj{t};  p2 = traj{t+1};
            if ~isempty(p1) && ~isempty(p2)
                v = p2 - p1;
                nv = norm(v);
                if nv > 0
                    sims(end+1) = dot(v, r) / nv;
                end
            end
        end
        if numel(sims) >= 2
            std_cos(t) = std(sims, 0);   % N-1 normalization
        elseif numel(sims) == 1
            std_cos(t) = 0;              % only one value → std = 0
        else
            std_cos(t) = NaN;
        end
    end
end

function cv_cos = compute_cv_cosine_similarity(group_dict, ref_dir, num_frames)
    keys_g  = keys(group_dict);
    cv_cos  = NaN(1, num_frames);
    eps_mu  = 1e-6;  % guard for near-zero mean

    for t = 1:num_frames
        r = ref_dir(:, t);
        if any(isnan(r)) || norm(r) == 0
            cv_cos(t) = NaN; 
            continue;
        end

        sims = [];
        for i = 1:numel(keys_g)
            traj = group_dict(keys_g{i});
            if numel(traj) < t+1, continue; end
            p1 = traj{t};  p2 = traj{t+1};
            if ~isempty(p1) && ~isempty(p2)
                v = p2 - p1;
                nv = norm(v);
                if nv > 0
                    sims(end+1) = dot(v, r) / nv;
                end
            end
        end

        if isempty(sims)
            cv_cos(t) = NaN;
        else
            mu = mean(sims);
            sigma = std(sims, 0);
            if abs(mu) > eps_mu
                cv_cos(t) = sigma / abs(mu);
            else
                cv_cos(t) = NaN;  % undefined / unstable if mean ~ 0
            end
        end
    end
end
