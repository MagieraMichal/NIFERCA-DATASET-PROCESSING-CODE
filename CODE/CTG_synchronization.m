%% Synchronization of digitalized CTG and fHR from annotations of fECG
clc; clear all; close all;

disp('Select .mat with fQRS annotations.');
[filename, pathname] = uigetfile('*.mat', 'Select fQRS annotations');
if isequal(filename,0)
   disp('Canceled.');
   return;
else
   filepath = fullfile(pathname, filename);
   disp(['Selected file: ', filepath]);
end

fQRS_annotation_data = load(filepath);
fQRS_annotation = fQRS_annotation_data.QRS(1,:); 


if size(fQRS_annotation_data.QRS, 1) >= 2
    qrs_labels = fQRS_annotation_data.QRS(2,:);
else
    qrs_labels = ones(1, length(fQRS_annotation)); % Fallback if no labels exist
end

disp('Select CSV file with digitalized CTG.');
[file, path] = uigetfile('*.csv', 'Select CSV file with digitalized CTG');
if isequal(file, 0)
    disp('Canceled.');
    return;
end
csv_file_path = fullfile(path, file);
csv_data = readtable(csv_file_path, 'Delimiter', ';');
CTG_x = csv_data.X;  
CTG_y = csv_data.Y; 

fs = 500; % Sampling frequency
time_diffs_fECG = diff(fQRS_annotation);
FHR_base = 60 ./ (time_diffs_fECG * (1 / fs)); 
t_fHR_fECG = cumsum(time_diffs_fECG) / fs;

phys_min = 50; 
phys_max = 200;
threshold_diff = 20; 
max_outliers = 5;


modes = {'noLabels', 'labels'};
processed_fHR = struct();

for m = 1:2
    modeName = modes{m};
    fHR_current = FHR_base;
    
   
    if strcmp(modeName, 'labels')
        valid_pair = (qrs_labels(1:end-1) == 1) & (qrs_labels(2:end) == 1);
        FHR_masked = fHR_current;
        FHR_masked(~valid_pair) = NaN;
        
        nan_idx = isnan(FHR_masked);
        if any(nan_idx)
            d = diff([false, nan_idx, false]);
            run_starts = find(d == 1);
            run_ends   = find(d == -1) - 1;
            for r = 1:numel(run_starts)
                a = run_starts(r);
                b = run_ends(r);
                L = b - a + 1;
                left  = a - 1;
                right = b + 1;
                hasL = (left  >= 1)                 && ~isnan(FHR_masked(left));
                hasR = (right <= numel(FHR_masked)) && ~isnan(FHR_masked(right));
                
               
                if (L == 1) && hasL && hasR
                    FHR_masked(a:b) = (FHR_masked(left) + FHR_masked(right)) / 2;
                else
                    if hasL && hasR
                        FHR_masked(a:b) = interp1([left, right], [FHR_masked(left), FHR_masked(right)], a:b, 'linear');
                    elseif hasL && ~hasR
                        FHR_masked(a:b) = FHR_masked(left);
                    elseif ~hasL && hasR
                        FHR_masked(a:b) = FHR_masked(right);
                    end
                end
            end
        end
        fHR_current = FHR_masked;
    end
    
    
    idx_out = find(fHR_current < phys_min | fHR_current > phys_max);
    for i = 1:length(idx_out)
        idx = idx_out(i);
        prev_idx = find(fHR_current(1:idx-1) >= phys_min & fHR_current(1:idx-1) <= phys_max, 1, 'last');
        next_idx = find(fHR_current(idx+1:end) >= phys_min & fHR_current(idx+1:end) <= phys_max, 1, 'first') + idx;
        if isempty(prev_idx), prev_idx = idx; end
        if isempty(next_idx), next_idx = idx; end
        fHR_current(idx) = mean([fHR_current(prev_idx), fHR_current(next_idx)]);
    end

  
    outlier_indx = [];
    for i = 1:length(fHR_current)-1
        if abs(fHR_current(i) - fHR_current(i+1)) > threshold_diff
            outlier_indx = [outlier_indx, i+1]; 
        end
    end
    
    i = 1;
    while i <= length(outlier_indx)
        idx = outlier_indx(i);
        prev_idx = find(~ismember(1:idx-1, outlier_indx), 1, 'last');
        next_idx = find(~ismember(idx+1:length(fHR_current), outlier_indx), 1, 'first') + idx;
        if isempty(prev_idx), prev_idx = idx; end
        if isempty(next_idx), next_idx = idx; end
        fHR_current(idx) = mean([fHR_current(prev_idx), fHR_current(next_idx)]);
        
        if i+1 <= length(outlier_indx) && outlier_indx(i+1) == outlier_indx(i) + 1
            count = 1;
            while (i+count <= length(outlier_indx)) && (outlier_indx(i+count) == outlier_indx(i) + count)
                count = count + 1;
                if count > max_outliers, break; end
            end
            i = i + count;
        else
            i = i + 1;
        end
    end


    num_outliers = length(outlier_indx);
    total_values = length(fHR_current);
    if num_outliers < 0.2 * total_values
        window_size = 10;
    else
        window_size = 30;
    end
    
    processed_fHR.(modeName) = movmean(fHR_current, window_size);
end


t_fHR_fECG = t_fHR_fECG(1:length(processed_fHR.noLabels));
filtered_fHR_fECG_noLabels = processed_fHR.noLabels; % primary synchronization input 
filtered_fHR_fECG_labels   = processed_fHR.labels;


figure()
plot(CTG_x, CTG_y, 'r', 'DisplayName', 'fHR from CTG');
hold on;
plot(t_fHR_fECG, filtered_fHR_fECG_noLabels, 'b', 'DisplayName', 'fHR from fECG (Basic)');
hold off;
title('Trend comparison of both signals (unsynchronized)');
xlabel('Time (s)'); ylabel('fHR (bpm)'); legend;

%% SYNCHRONIZATION
if isrow(filtered_fHR_fECG_noLabels), filtered_fHR_fECG_noLabels = filtered_fHR_fECG_noLabels'; end
if isrow(filtered_fHR_fECG_labels), filtered_fHR_fECG_labels = filtered_fHR_fECG_labels'; end
if isrow(CTG_y), CTG_y = CTG_y'; end

figure;
subplot(2,1,1);
plot(t_fHR_fECG, filtered_fHR_fECG_noLabels, 'b','LineWidth',1);
title('fHR from fECG (choose the synchronization points)');
xlabel('Time (s)'); ylabel('fHR (bpm)'); grid on; hold on;
subplot(2,1,2);
plot(CTG_x, CTG_y, 'r', 'LineWidth',1);
title('fHR from CTG (choose the synchronization points)');
xlabel('Time (s)'); ylabel('fHR (bpm)'); grid on; hold on;

x_fECG = []; x_CTG = [];
done = false;
while ~done
    subplot(2,1,1);
    [x1, ~, btn1] = ginput(1);
    if isempty(x1) || btn1 == 13 
        done = true; break;
    end
 
    plot(x1, interp1(t_fHR_fECG, filtered_fHR_fECG_noLabels, x1, 'linear', 'extrap'), 'ko');
    x_fECG(end+1,1) = x1;
    
    subplot(2,1,2);
    [x2, ~, btn2] = ginput(1);
    if isempty(x2) || btn2 == 13
        disp('Error: more points selected from fECG than from CTG. Selection canceled.');
        return;
    end
    plot(x2, interp1(CTG_x, CTG_y, x2, 'linear', 'extrap'), 'ko');
    x_CTG(end+1,1) = x2;
end

if length(x_fECG) ~= length(x_CTG)
    error('Error: number of selected points for fECG and CTG is different.');
end

t_CTG_interp = interp1(x_CTG, x_fECG, CTG_x, 'linear', 'extrap');
t_fECG_sync = t_fHR_fECG;
y_CTG_sync = CTG_y;

max_duration = 1200;  % maximal duration (s)
t_fHR_fECG_start = t_fECG_sync(1);
t_CTG_start = t_CTG_interp(1);
common_start = max(t_fHR_fECG_start, t_CTG_start);
common_end = min([t_fECG_sync(end), t_CTG_interp(end), common_start + max_duration]);


start_idx_fECG = find(t_fECG_sync >= common_start, 1);
end_idx_fECG = find(t_fECG_sync <= common_end, 1, 'last');
if ~isempty(start_idx_fECG) && ~isempty(end_idx_fECG)
    t_fECG_sync = t_fECG_sync(start_idx_fECG:end_idx_fECG);
    filtered_fHR_fECG_noLabels = filtered_fHR_fECG_noLabels(start_idx_fECG:end_idx_fECG);
    filtered_fHR_fECG_labels = filtered_fHR_fECG_labels(start_idx_fECG:end_idx_fECG);
end


start_idx_CTG = find(t_CTG_interp >= common_start, 1);
end_idx_CTG = find(t_CTG_interp <= common_end, 1, 'last');
if ~isempty(start_idx_CTG) && ~isempty(end_idx_CTG)
    t_CTG_interp = t_CTG_interp(start_idx_CTG:end_idx_CTG);
    y_CTG_sync = y_CTG_sync(start_idx_CTG:end_idx_CTG);
end

figure()
plot(t_fECG_sync, filtered_fHR_fECG_noLabels, 'b', 'DisplayName', 'fHR from fECG (Basic)','LineWidth',1);
hold on;
plot(t_CTG_interp, y_CTG_sync, 'r', 'DisplayName', 'fHR from CTG','LineWidth',1);
hold off;
title('Synchronized fHR signals (after trim, max 1200s)');
xlabel('Time (s)'); ylabel('fHR (bpm)');
legend(); grid on;

%% Synchronized data save – CTG and BOTH fHR versions
disp('--- SAVING FILES ---');

CTG_sync = [y_CTG_sync'; t_CTG_interp'];
[file, path] = uiputfile('CTG_sync_X.mat', 'Save CTG file as:');
if ~isequal(file, 0)
    save(fullfile(path, file), 'CTG_sync');
    disp(['Saved: ', file]);
end

fECG_fHR_annotation = [filtered_fHR_fECG_noLabels'; t_fECG_sync];
[file, path] = uiputfile('fECG_fHR_annotation_X.mat', 'Save BASIC fHR (No Labels) as:');
if ~isequal(file, 0)
    save(fullfile(path, file), 'fECG_fHR_annotation');
    disp(['Saved: ', file]);
end

fECG_fHR_annotation_zeros = [filtered_fHR_fECG_labels'; t_fECG_sync];
[file, path] = uiputfile('fECG_fHR_annotation_zeros_X.mat', 'Save ZEROS fHR (With Labels) as:');
if ~isequal(file, 0)
    save(fullfile(path, file), 'fECG_fHR_annotation_zeros');
    disp(['Saved: ', file]);
end