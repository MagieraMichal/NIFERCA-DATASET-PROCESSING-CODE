%% aECG preprocessing
close all; clear all; clc;


[filename, pathname] = uigetfile('*.mat', 'Select cleaned aECG file');
if isequal(filename, 0)
    disp('File was not selected');
    return;
else
    filepath = fullfile(pathname, filename);
    disp(['Selected file: ', filepath]);
end


data = load(filepath);


var_names = fieldnames(data);

data_full = data.(var_names{1});


[num_leads, num_samples] = size(data_full);


fs = 500; % Sampling frequency (Hz)

f1_bs = 45; f2_bs = 55; % Bandstop frequencies (Hz)
wn_bs = [f1_bs/(fs/2), f2_bs/(fs/2)];

f1_bp = 3; f2_bp = 100; % Bandpass frekvencies (Hz)
wn_bp = [f1_bp/(fs/2), f2_bp/(fs/2)];

data_bandstop_all = zeros(size(data_full));  
simple_filtered_aECG = zeros(size(data_full));  

for lead = 1:num_leads
    [data_bandstop, d] = bandstop(data_full(lead, :), wn_bs);
    data_bandstop_all(lead, :) = data_bandstop;
 
    [data_filtered, e] = bandpass(data_bandstop, wn_bp);
    simple_filtered_aECG(lead, :) = data_filtered;
end

% Isoline correction
for i = 1:size(simple_filtered_aECG, 1)
    simple_filtered_aECG(i, :) = simple_filtered_aECG(i, :) - mean(simple_filtered_aECG(i, :));
end

[~, num_samples] = size(simple_filtered_aECG);
lead_to_plot = 2;  % aECG channel to plot

t_raw = (0:size(data_full, 2)-1)/fs;
time = (0:num_samples - 1) / fs;

figure();
subplot(2,1,1)
plot(t_raw, data_full(lead_to_plot, :));
title('Raw aEKG signal');
xlabel('Time (s)');
ylabel('Amplitude (-)');
%ylim([-30 35])
xlim([10 20])

subplot(2,1,2)
plot(time, simple_filtered_aECG(lead_to_plot, :));
title('Initially preprocessed aECG signal');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
%ylim([-30 35])
xlim([10 20])

% SIGNAL TRIM

trim_start_time = 1.9; % Trimmed from 0 (s) - signal start
start_idx = round(trim_start_time * fs) + 1;
trim_end_time = 1201.9; % Signal end (s)
end_idx = round(trim_end_time * fs);

if start_idx < 1 || end_idx > size(simple_filtered_aECG, 2)
        error('The selected time period is outside the data range.');
end
simple_filtered_aECG = simple_filtered_aECG(:, start_idx:end_idx);


t_raw = (0:size(data_full, 2)-1)/fs;
t_trimed =(0:size(simple_filtered_aECG, 2)-1)/fs;
figure();
subplot(2,1,1)
plot(t_raw, data_full(lead_to_plot, :));
title('Raw aECG signal');
xlabel('Time (s)');
ylabel('Amplitude (-)');
%ylim([-30 35])
xlim([0 20])

subplot(2,1,2)
plot(t_trimed, simple_filtered_aECG(lead_to_plot, :));
title('Initially filtered and trimmed aECG signal');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
%ylim([-30 35])
xlim([0 20])

%% SAVE - IF NO NEED FOR PERIODIC NOISE FILTRATION
filtered_aECG = simple_filtered_aECG;
[file_name, file_path] = uiputfile('*.mat', 'Save as');

if isequal(file_name, 0)
    disp('The save has been canceled.');
else
    full_file_name = fullfile(file_path, file_name);
    save(full_file_name, 'filtered_aECG');
    disp(['The file was saved as: ', full_file_name]);
end

%% PERIODIC NOISE DETECTION AND FILTRATION

num_positions = 15; % NUMBER OF POSITIONS TO MARK
channel_to_mark = 1; % 1 OF 12 CHANNELS FROM aECG TO MARK P.NOISE POSITIONS
selected_channels = [1,2,5,6,7,8,9,10,11,12];
sg_order = 3; % polynomial order of the Savitzky-Golay filter
sg_frame = 19; % window size (samples) of the Savitzky-Golay filter


num_leads = size(simple_filtered_aECG, 1);
samples = size(simple_filtered_aECG, 2);

signal_to_mark = simple_filtered_aECG(channel_to_mark, :);
time = (0:samples-1) / fs;


figure;
plot(time, signal_to_mark, 'b'); hold on;
title(['Select ', num2str(num_positions), ' noise positions']);
xlabel('Time (s)');
ylabel('Amplitude (μV)');
xlim([5 25]);
%ylim([-100 100]);

[noise_positions, ~] = ginput(num_positions);
noise_positions = round(noise_positions * fs);  


for pos = noise_positions
    xline(pos / fs, 'r--', 'LineWidth', 1.5);
end
hold off;


if length(noise_positions) > 1
    average_period = median(diff(noise_positions)); 
else
    error('At least 2 marked positions are required to calculate the average period.');
end

if isempty(selected_channels)
    error('No channel selected for filtering.');
end

filtered_aECG = simple_filtered_aECG;
segment_length = round(0.2 * fs);

for lead = selected_channels
    abs_deriv = abs(diff(simple_filtered_aECG(lead, :)));
    threshold = 4* mean(abs_deriv);

    detected_positions = sort(noise_positions);
    current_position = noise_positions(end);

  
    dynamic_positions = noise_positions; 

    while current_position + average_period < samples
        search_start = round(current_position + 0.8 * average_period);
        search_end = round(current_position + 1.2 * average_period);

        if search_end > samples, break; end

        segment_deriv = abs_deriv(search_start:search_end);
        [max_value, max_idx] = max(segment_deriv);

        if max_value > threshold
            new_position = search_start + max_idx;
            detected_positions = [detected_positions(:)', new_position]; 

            
            if length(dynamic_positions) >= 10 % Store the last 10 detected positions.
                dynamic_positions(1) = []; 
            end
            dynamic_positions = [dynamic_positions(:)', new_position]; 

           
            average_period = median(diff(dynamic_positions)); 

            current_position = new_position;
        else
            current_position = current_position + average_period;
        end
    end


    for pos_idx = 1:length(detected_positions)
        center_idx = detected_positions(pos_idx);
        start_idx = max(1, center_idx - floor(segment_length / 2));
        end_idx = min(samples, center_idx + floor(segment_length / 2) - 1);

        segment = simple_filtered_aECG(lead, start_idx:end_idx);

        if length(segment) == segment_length
            filtered_aECG(lead, start_idx:end_idx) = sgolayfilt(segment, sg_order, sg_frame);
        end
    end
end

% ------------- VISUAL 1

lead = channel_to_mark; % OR CHANGE TO OTHER CHANNEL
signal_to_mark = simple_filtered_aECG(lead, :);
abs_deriv = abs(diff(signal_to_mark));
threshold = 4 * mean(abs_deriv);
time_deriv = (1:length(abs_deriv)) / fs;

figure
subplot(3,1,1);
plot(time, signal_to_mark); hold on;
title('aECG signal before marking and detection of periodic noise');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
xlim([10 30]);

subplot(3,1,2);
plot(time, signal_to_mark); hold on;

for pos = detected_positions(1,(1:1:31))
    xline(pos / fs, 'r--', 'LineWidth', 1.5);
end
title('aECG signal with detected positions of periodic noise');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
xlim([10 30]);
hold off;
subplot(3,1,3);
plot(time_deriv, abs_deriv, 'r'); hold on;
yline(threshold, 'k--', 'threshold', 'LineWidth', 1);
title('Absolute signal derivative');
xlabel('Time (s)');
ylabel('|dV/dt| (μV/s)');
xlim([10 30]);

%% VISUAL 2

lead_to_plot = 8;
figure;
subplot(3, 1, 1);
plot(time, simple_filtered_aECG(lead_to_plot, :));
title('Original, preprocessed aECG signal');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
xlim([20 30]);

subplot(3,1,2);
plot(time, simple_filtered_aECG(lead_to_plot, :)); hold on;

for pos = detected_positions(1,(1:1:40))
    xline(pos / fs, 'r--', 'LineWidth', 1.5);
end
title('aECG signal with detected positions of periodic noise');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
xlim([20 30]);

subplot(3, 1, 3);
plot(time, filtered_aECG(lead_to_plot, :));
title('aECG signal after periodic noise filtering');
xlabel('Time (s)');
ylabel('Amplitude (μV)');
xlim([20 30]);


%% aECG SAVE AFTER FILTRATION

[file_name, file_path] = uiputfile('*.mat', 'Save as','aECG_filtered_X');
if isequal(file_name, 0)
    disp('The save has been canceled.');
else
    full_file_name = fullfile(file_path, file_name);
    save(full_file_name, 'filtered_aECG');
    disp(['The file was saved as:', full_file_name]);
end


