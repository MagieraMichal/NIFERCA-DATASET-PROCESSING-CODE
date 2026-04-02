clc; clear all; close all
% Detected fHR calculation and save

disp('Loading of detected fQRS points.');
[filename, pathname] = uigetfile('*.mat', 'Select detected fQRS.');
if isequal(filename,0)
   disp('File was not selected.');
   return;
else
   filepath = fullfile(pathname, filename);
   disp(['Selected file: ', filepath]);
end

fs = 500;%sampling frequency

fQRS_detected = load(filepath);
fQRS_detected = fQRS_detected.fQRS_detected.QRS_12; %replace X for nubmer in ".QRS_X" based on the channel for fHR calculation
%!!! Best channel is recommended to be picked after R-R comparison between detected and annotated fQRS !!!

time_diffs_detected = diff(fQRS_detected);
fECG_fHR_detected = 60 ./ (time_diffs_detected * (1 / fs)); 
t_fECG_fHR_detected = cumsum(time_diffs_detected) / fs;

phys_min = 50; %physiological minimum
phys_max = 200; %physiological maximum

fECG_fHR_original = fECG_fHR_detected;

idx_out = find(fECG_fHR_detected < phys_min | fECG_fHR_detected > phys_max);

for i = 1:length(idx_out)
    idx = idx_out(i);
    
    prev_idx = find(fECG_fHR_detected(1:idx-1) >= phys_min & fECG_fHR_detected(1:idx-1) <= phys_max, 1, 'last');
    next_idx = find(fECG_fHR_detected(idx+1:end) >= phys_min & fECG_fHR_detected(idx+1:end) <= phys_max, 1, 'first') + idx;
    
    if isempty(prev_idx)
        prev_idx = idx; 
    end
    if isempty(next_idx)
        next_idx = idx; 
    end

    fECG_fHR_detected(idx) = mean([fECG_fHR_detected(prev_idx), fECG_fHR_detected(next_idx)]);
end

threshold_diff = 20; % Threshold difference between two fHR values
max_outliers = 5; % Maximal value of consecutive outliners
outlier_indx = [];

for i = 1:length(fECG_fHR_detected)-1
    if abs(fECG_fHR_detected(i) - fECG_fHR_detected(i+1)) > threshold_diff
        outlier_indx = [outlier_indx, i+1]; 
    end
end

i = 1;
while i <= length(outlier_indx)
    idx = outlier_indx(i);
    
    prev_idx = find(~ismember(1:idx-1, outlier_indx), 1, 'last');
    next_idx = find(~ismember(idx+1:length(fECG_fHR_detected), outlier_indx), 1, 'first') + idx;
    
    if isempty(prev_idx)
        prev_idx = idx; 
    end
    if isempty(next_idx)
        next_idx = idx; 
    end

    fECG_fHR_detected(idx) = mean([fECG_fHR_detected(prev_idx), fECG_fHR_detected(next_idx)]);
    
    if i+1 <= length(outlier_indx) && outlier_indx(i+1) == outlier_indx(i) + 1
        count = 1;
        while (i+count <= length(outlier_indx)) && (outlier_indx(i+count) == outlier_indx(i) + count)
            count = count + 1;
            if count > max_outliers
                break;
            end
        end
        i = i + count;
    else
        i = i + 1;
    end
end

num_outliers = length(outlier_indx);
total_values = length(fECG_fHR_detected);
if num_outliers < 0.2 * total_values
    window_size = 10;
else
    window_size = 30;
end

filtered_fECG_fHR_detected = movmean(fECG_fHR_detected, window_size);
t_fECG_fHR_detected2 = t_fECG_fHR_detected(1:length(filtered_fECG_fHR_detected));


valid_idx = idx_out(idx_out <= length(t_fECG_fHR_detected2));
valid_outlier_idx = outlier_indx(outlier_indx <= length(t_fECG_fHR_detected2));

figure();
plot(t_fECG_fHR_detected2, filtered_fECG_fHR_detected, 'g', 'LineWidth', 1);
hold on;
plot(t_fECG_fHR_detected2(valid_idx), fECG_fHR_original(valid_idx), 'ko');
plot(t_fECG_fHR_detected2(valid_outlier_idx), fECG_fHR_original(valid_outlier_idx), 'ro');
legend('Filtered fHR from detected fQRS points', 'Out of the phys. range', 'Outlier values');
xlabel('Time (s)');
ylabel('fHR (bpm)');
grid on;
hold off;


%% Detected fHR save

fECG_fHR_detected = [filtered_fECG_fHR_detected; t_fECG_fHR_detected2];

[file, path] = uiputfile('fECG_fHR_detected_X.mat', 'Save as:');

if isequal(file, 0) || isequal(path, 0)
    disp('Save canceled.');
else
    save(fullfile(path, file), 'fECG_fHR_detected');
    disp(['Successfully saved to : ', fullfile(path, file)]);
end
