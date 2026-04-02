%% fECG extraction and detection of mQRS + fQRS
clc; clear all; close all;

disp('Select .m file with the aECG signal.');
[infile, inpath] = uigetfile('*.mat', 'Select aECG file');
if isequal(infile, 0)
    disp('File selection canceled.'); return; 
end

data = load(fullfile(inpath, infile));
var_names = fieldnames(data);
aECG = data.(var_names{1}); 
fprintf('Successfully loaded %s\n', infile);

[channels, samples] = size(aECG);
fs = 500;
channel_to_plot = 8;
results = struct();

for i = 1:channels
    input_signal = aECG(i, :); 
    input_signal_PCA = aECG([1,2,3,4,5,6,7,8,9,10,11,12], :);
    mQRS_ref = mQRS_annotation(input_signal_PCA, fs);

    [oriented, filpped] = correct_polarity(input_signal, mQRS_ref, fs);
    
    mQRS_ref = QRS_max(oriented, mQRS_ref, fs, 0.05,1); 
    
    %fECG extraction
    [fECG, template] = sequential_analysis(mQRS_ref, oriented, length(mQRS_ref)-3, fs);
      
    fQRS = detector_CWT(fECG, fs, 0.3);
    %fQRS = QRS_max(fECG, fQRS, fs, 0.05,0);
    
    if filpped
        fECG = -fECG;
        template = -template;
    end

    results(i).mQRS_ref = mQRS_ref;
    results(i).fECG = fECG;
    results(i).template = template;
    results(i).fQRS = fQRS;

end

t = (0:samples - 1) / fs;

%
plot_aECG = aECG(channel_to_plot, :);
plot_template = results(channel_to_plot).template;
plot_fECG = results(channel_to_plot).fECG;


plot_mQRS = results(channel_to_plot).mQRS_ref;
plot_fQRS = results(channel_to_plot).fQRS;


%m_idxs_aECG = QRS_max(plot_aECG, plot_mQRS, fs, 0.05);
%m_idxs_temp = QRS_max(plot_template, plot_mQRS, fs, 0.05);
%f_idxs_fECG = QRS_max(plot_fECG, plot_fQRS, fs, 0.05);
%f_idxs_plot1 = f_idxs_fECG;


figure();
ax1 = subplot(3,1,1);
plot(t, plot_aECG, 'k','LineWidth', 1); hold on;
plot(plot_mQRS/fs, plot_aECG(plot_mQRS), 'r*', 'MarkerSize', 8, 'LineWidth', 1);
plot(plot_fQRS/fs, plot_aECG(plot_fQRS), 'b*', 'MarkerSize', 8, 'LineWidth', 1);
title('aECG with mQRS and fQRS');

xlabel('Time (s)'); ylabel('Amplitude (μV)');
grid on; hold off;
xlim ([10 20]);
lgd1 = legend('Signal', 'mQRS', 'fQRS', 'Orientation','horizontal');
box on;

ax2 = subplot(3,1,2);
plot(t, plot_template, 'k','LineWidth', 1); hold on;

plot(plot_mQRS/fs, plot_template(plot_mQRS), 'r*', 'MarkerSize', 8, 'LineWidth', 1);
title('Created template of mECG');
xlabel('Time (s)'); ylabel('Amplitude (μV)');
grid on; hold off;
xlim ([10 20]);
lgd2 = legend('Template', 'mQRS', 'Orientation','horizontal');
box on;

ax3 = subplot(3,1,3);
plot(t, plot_fECG, 'k','LineWidth', 1); hold on;
plot(plot_fQRS/fs, plot_fECG(plot_fQRS), 'b*', 'MarkerSize', 8, 'LineWidth', 1);
title('Extracted fECG with fQRS');
xlabel('Time (s)'); ylabel('Amplitude (μV)');
grid on; hold off;
xlim ([10 20]);
lgd3 = legend('fECG', 'fQRS', 'Orientation','horizontal');
box on;

linkaxes([ax1, ax2, ax3], 'x');
%
fECG = struct();
mQRS_detected = struct();
fQRS_detected = struct();

for i = 1:12
    ecg_name  = sprintf('fECG_%d', i);
    mqrs_name = sprintf('QRS_%d', i);
    fqrs_name = sprintf('QRS_%d', i);
    
    fECG.(ecg_name) = results(i).fECG;
    mQRS_detected.(mqrs_name) = results(i).mQRS_ref;     
    fQRS_detected.(fqrs_name) = results(i).fQRS;
end


%% SAVE
% uncomment what to save

        % [file, path] = uiputfile('fECG_X.mat', 'Save fECG');
        % if file ~= 0
        %     save(fullfile(path, file), 'fECG');
        % end

        % [file, path] = uiputfile('mQRS_detected_X.mat', 'Save detected mQRS');
        % if file ~= 0
        %     save(fullfile(path, file), 'mQRS_detected');
        % end

        [file, path] = uiputfile('fQRS_detected_X.mat', 'Save detected fQRS');
        if file ~= 0
            save(fullfile(path, file), 'fQRS_detected');
        end

