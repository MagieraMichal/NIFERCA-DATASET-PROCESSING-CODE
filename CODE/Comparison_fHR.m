%%
clc; clear all; close all;

function createDoubleArrowAnnotation(ax, f, x_range)
    y_start = f(x_range(1));
    y_end = f(x_range(2));
    norm_x = normalizeCoordinate(ax, x_range);
    norm_y = normalizeCoordinate(ax, [y_start, y_end], 'y');
    annotation('doublearrow', norm_x, norm_y, 'LineWidth', 1); 
end

function norm_coord = normalizeCoordinate(ax, data_coord, coord_type)
    if nargin < 3
        coord_type = 'x';
    end
    ax_lim = get(ax, [upper(coord_type) 'Lim']);
    ax_pos = get(ax, 'Position');
    norm_coord = (data_coord - ax_lim(1)) / diff(ax_lim);
    if strcmpi(coord_type, 'x')
        norm_coord = norm_coord * ax_pos(3) + ax_pos(1);
    else
        norm_coord = norm_coord * ax_pos(4) + ax_pos(2);
    end
end

function createTextboxAnnotation(ax, f, x_range, str)
    mid_x = mean(x_range);
    mid_y = f(mid_x) + 0.013 * range(ax.YLim);
    norm_mid_x = normalizeCoordinate(ax, mid_x);
    norm_mid_y = normalizeCoordinate(ax, mid_y, 'y');
    ht = annotation('textbox', [norm_mid_x, norm_mid_y, 0.1, 0.05], ...
        'String', str, ...
        'FitBoxToText', 'on', ...
        'EdgeColor', 'none', ...           
        'BackgroundColor', 'none', ...   
        'HorizontalAlignment', 'center');
    ht.Position(1) = ht.Position(1) - ht.Position(3)/2;
end

%___________________________________________________________
%--!! COMPARISON of fHR from CTG and fHR from annotations 
% IN SEPARATE FOLDERS WITH ITS SUFFIXES 1-12...THIS SCRIPT WORKS FOR 12VS12 SIGNALS!!-- 
segment_labels = {'r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'r7','r8', 'r9', 'r10', 'r11', 'r12'};

%files must be selected in order 1-12
[ecgfiles, ecgpath] = uigetfile('*.mat', 'Select 12 .mat fHR files from fECG annotations.', 'MultiSelect', 'on');
if isequal(ecgfiles, 0)
    disp('No file selected.'); return;
end
if ischar(ecgfiles), ecgfiles = {ecgfiles}; end
if length(ecgfiles) ~= 12 
    error('Exactly 12 files must be selected.');
end


ecg_nums = cellfun(@(x) str2double(regexp(x, '\d+', 'match', 'once')), ecgfiles);
[~, ecg_sort_idx] = sort(ecg_nums);
ecgfiles = ecgfiles(ecg_sort_idx);

[ctgfiles, ctgpath] = uigetfile('*.mat', 'Select 12 .mat fHR files from digitalized CTG.', 'MultiSelect', 'on');
if isequal(ctgfiles, 0)
    disp('No file selected.'); return;
end
if ischar(ctgfiles), ctgfiles = {ctgfiles}; end
if length(ctgfiles) ~= 12
    error('Exactly 12 files must be selected.');
end


ctg_nums = cellfun(@(x) str2double(regexp(x, '\d+', 'match', 'once')), ctgfiles);
[~, ctg_sort_idx] = sort(ctg_nums);
ctgfiles = ctgfiles(ctg_sort_idx);

rmse_all = zeros(12,1);
mae_all = zeros(12,1);
medae_all = zeros(12,1);
spearman_all = zeros(12,1);
bias_med_all = zeros(12,1);
N_all = zeros(12,1);
dur_all = zeros(12,1);

fecgfile = strings(12,1);
ctgfile = strings(12,1);

ALL_fECG = [];
ALL_CTG = [];
time_concat = [];
total_time = 0;
segment_duration_min = 20;

for i = 1:12
   
    fECG_data = load(fullfile(ecgpath, ecgfiles{i}));
    CTG_data = load(fullfile(ctgpath, ctgfiles{i}));
    
    fecg_vars = fieldnames(fECG_data);
    fECG_fHR = fECG_data.(fecg_vars{1});
    CTG = CTG_data.CTG_sync;
    
    fHR_fecg = fECG_fHR(1, :);
    t_fHR_fecg = fECG_fHR(2, :);
    y_CTG = CTG(1, :);
    t_CTG = CTG(2, :);
    
    fHR_fECG_interp = interp1(t_fHR_fecg, fHR_fecg, t_CTG, 'linear');
    valid = isfinite(fHR_fECG_interp) & isfinite(y_CTG);
    fHR_fECG_interp_valid = fHR_fECG_interp(valid);
    y_CTG_valid = y_CTG(valid);
    t_CTG_valid = t_CTG(valid);
    
    N_all(i) = numel(fHR_fECG_interp_valid);
    if ~isempty(t_CTG_valid)
        dur_all(i) = t_CTG_valid(end) - t_CTG_valid(1);
    else
        dur_all(i) = NaN;
    end
    
    fecgfile(i) = string(ecgfiles{i});
    ctgfile(i) = string(ctgfiles{i});
    
    d  = fHR_fECG_interp_valid - y_CTG_valid;
    diff_signal = abs(d);
    
    rmse = sqrt(mean((fHR_fECG_interp_valid - y_CTG_valid).^2, 'omitnan'));
    mae = mean(abs(fHR_fECG_interp_valid - y_CTG_valid), 'omitnan');
    medae = median(abs(fHR_fECG_interp_valid - y_CTG_valid), 'omitnan');
    rho_s = corr(fHR_fECG_interp_valid(:), y_CTG_valid(:), 'Type','Spearman');
    bias_med = median(d, 'omitnan');
    
    rmse_all(i) = rmse;
    mae_all(i) = mae;
    medae_all(i) = medae;
    spearman_all(i) = rho_s;
    bias_med_all(i) = bias_med; 
    
    figure('Name', sprintf('Record %s', segment_labels{i}));
    subplot(2,1,1);
    hold on;
    plot(t_CTG, y_CTG, 'Color', [0.76 0 0], 'LineWidth', 1, 'DisplayName', 'fHR z KTG');
    plot(t_CTG, fHR_fECG_interp, 'b', 'LineWidth', 1, 'DisplayName', 'fHR z fEKG (anotace)');
    hold off;
    xlabel('Time (s)');
    ylabel('fHR (bpm)');
    title(sprintf('Record %s', segment_labels{i}));
    legend();
    grid on;
    
    subplot(2,1,2);
    plot(t_CTG_valid, diff_signal, 'k', 'LineWidth', 1);
    xlabel('Time (s)');
    ylabel('Absolute error (bpm)');
    title(sprintf('Record %s - Absolute error', segment_labels{i}));
    grid on;
    
    ALL_fECG = [ALL_fECG, fHR_fECG_interp_valid(:)'];
    ALL_CTG = [ALL_CTG, y_CTG_valid(:)'];
    
    t_CTG_shifted = t_CTG_valid + total_time;
    time_concat = [time_concat, t_CTG_shifted(:)'];
    total_time = total_time + 1200; % 20 minutes shift per record
end

disp('---------------------------------------------');
disp('Results:');
for i = 1:12

    fprintf(['Záznam %s: RMSE = %.2f bpm | MAE = %.2f | MedAE = %.2f | Bias_med = %.2f bpm | ', ...
             'Rho_s = %.2f\n'], ...
            segment_labels{i}, ...
            rmse_all(i), mae_all(i), medae_all(i), bias_med_all(i), spearman_all(i));
end
disp('---------------------------------------------');

valid_all = isfinite(ALL_fECG) & isfinite(ALL_CTG);
ALL_fHR_fECG_valid = ALL_fECG(valid_all);
ALL_CTG_valid = ALL_CTG(valid_all);
time_concat_valid = time_concat(valid_all);

N_ds = numel(ALL_fHR_fECG_valid);
d_all = ALL_fHR_fECG_valid - ALL_CTG_valid;
diff_all = abs(d_all);

rmse_ds = sqrt(mean((ALL_fHR_fECG_valid - ALL_CTG_valid).^2, 'omitnan'));
mae_ds = mean(abs(ALL_fHR_fECG_valid - ALL_CTG_valid), 'omitnan');
medae_ds = median(abs(ALL_fHR_fECG_valid - ALL_CTG_valid), 'omitnan');
rho_ds = corr(ALL_fHR_fECG_valid(:), ALL_CTG_valid(:), 'Type','Spearman');
bias_ds = median(d_all, 'omitnan');


fprintf(['ALL: N=%d | RMSE=%.2f | MAE=%.2f | MedAE=%.2f | Bias_med=%.2f | ', ...
         'Rho_s=%.2f \n'], ...
         N_ds, rmse_ds, mae_ds, medae_ds, bias_ds, rho_ds);

figure();
hold on;
plot(time_concat_valid / 60, ALL_CTG_valid, 'r', 'LineWidth', 1, 'DisplayName', 'fHR from CTG (reference)');
plot(time_concat_valid / 60, ALL_fHR_fECG_valid, 'b', 'LineWidth', 1, 'DisplayName', 'fHR from fECG');
xticks(0:20:240);
xlim([0, 240]);
arrow_y = max([ALL_fHR_fECG_valid, ALL_CTG_valid]) + 10;
f_arrow = @(x) arrow_y;
ax = gca;
for i = 1:length(segment_labels)
    x_start = (i-1) * segment_duration_min;
    x_end   = i * segment_duration_min;
    x_range = [x_start, x_end];
    
    createDoubleArrowAnnotation(ax, f_arrow, x_range);
    createTextboxAnnotation(ax, f_arrow, x_range, segment_labels{i});
end
hold off;
fontsize(35,"points");
legend(Orientation="horizontal");
grid on;
xlabel('Time (min)');
ylabel('Fetal heart rate (bpm)');
fontname("Times New Roman");
box on;

figure();
hold on;

plot(time_concat_valid / 60, diff_all, 'k', 'LineWidth', 1);
xticks(0:20:240);
xlim([0, 240]);
ax = gca;
arrow_y_diff = max(diff_all) + 1.27;
for i = 1:length(segment_labels)
    x1 = (i-1) * segment_duration_min;
    x2 = i * segment_duration_min;
    x_range = [x1, x2];
    createDoubleArrowAnnotation(ax, @(x) arrow_y_diff, x_range);
    createTextboxAnnotation(ax, @(x) arrow_y_diff, x_range, segment_labels{i});
end
hold off;
grid on;
fontsize(35,"points");
xlabel('Time (min)');
ylabel('Absolute error (bpm)');
fontname("Times New Roman");
box on;

%% SAVE 
T = table( ...
    string(segment_labels(:)), ...
    fecgfile, ctgfile, ...
    N_all, dur_all, ...
    rmse_all, mae_all, medae_all, bias_med_all, spearman_all, ...
    'VariableNames', { ...
        'Record', ...
        'fHR_annot_file', 'fHR_CTG_file', ...
        'N', 'Duration_s', ...
        'RMSE', 'MAE', 'MedAE', 'Bias_med', 'Rho_s'} ...
);

T_all = table( ...
    "ALL", string(missing), string(missing), ...
    N_ds, NaN, ...                           
    rmse_ds, mae_ds, medae_ds, bias_ds, rho_ds, ...
    'VariableNames', T.Properties.VariableNames ...
);

[ofile, opath] = uiputfile('fHR_comparison_annot_vs_CTG.xlsx', 'Save the results as:');
if isequal(ofile,0) || isequal(opath,0)
    disp('Save was canceled.');
else
out_xlsx = fullfile(opath, ofile);
    try
       writetable(T, out_xlsx, 'FileType','spreadsheet', 'Sheet','PerSegment');
       writetable(T_all, out_xlsx, 'FileType','spreadsheet', 'Sheet','Dataset_ALL');
       disp(['Table saved to: ', out_xlsx]);
    catch 
       warning('Save failed. Please ensure the Excel file is not currently open.');
    end
end


%% Annotated fHR and Detected fHR comparison
clc; clear all; close all;
segment_labels = {'r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'r7','r8', 'r9', 'r10', 'r11', 'r12'};

[ref_files, ref_path] = uigetfile('*.mat', 'Select 12 fHR files from fECG annotations (reference).', 'MultiSelect', 'on');
if isequal(ref_files, 0), disp('No file was selected.'); return; end
if ischar(ref_files), ref_files = {ref_files}; end
if length(ref_files) ~= 12
    error('Exactly 12 files must be selected.');
end

ref_nums = cellfun(@(x) str2double(regexp(x, '\d+', 'match', 'once')), ref_files);
[~, ref_sort_idx] = sort(ref_nums);
ref_files = ref_files(ref_sort_idx);

[det_files, det_path] = uigetfile('*.mat', 'Select 12 fHR files from fECG detections.', 'MultiSelect', 'on');
if isequal(det_files, 0), disp('No file was selected.'); return; end
if ischar(det_files), det_files = {det_files}; end
if length(det_files) ~= 12
    error('Exactly 12 files must be selected.');
end


det_nums = cellfun(@(x) str2double(regexp(x, '\d+', 'match', 'once')), det_files);
[~, det_sort_idx] = sort(det_nums);
det_files = det_files(det_sort_idx);

rmse_all = zeros(12,1);
mae_all = zeros(12,1);
medae_all = zeros(12,1);
spearman_all = zeros(12,1);
bias_med_all = zeros(12,1);
N_all = zeros(12,1);
dur_all = zeros(12,1);

annotfile = strings(12,1);
detecfile  = strings(12,1);

ALL_annot = [];    
ALL_detec = [];
time_concat = []; 
total_time = 0;
segment_duration_min = 20;

for i = 1:12
    annot_data = load(fullfile(ref_path, ref_files{i}));
    detec_data = load(fullfile(det_path, det_files{i}));
    
    annot_vars = fieldnames(annot_data);
    annotations = annot_data.(annot_vars{1});
    detections = detec_data.fECG_fHR_detected;  
    
    annot_fHR = annotations(1, :);
    t_annot = annotations(2, :);
    detec_fHR = detections(1, :);
    t_detec = detections(2, :);
    
    detec_interp = interp1(t_detec, detec_fHR, t_annot, 'linear');
    valid = isfinite(annot_fHR) & isfinite(detec_interp);
    
    annot_fHR_valid = annot_fHR(valid);
    detec_interp_valid = detec_interp(valid);
    t_detec_valid = t_annot(valid);
    
    N_all(i) = numel(annot_fHR_valid);
    if ~isempty(t_detec_valid)
        dur_all(i) = t_detec_valid(end) - t_detec_valid(1);
    else
        dur_all(i) = NaN;
    end
    
    annotfile(i) = string(ref_files{i});
    detecfile(i) = string(det_files{i});
    
    d  = detec_interp_valid - annot_fHR_valid;
    diff_signal = abs(d);
    
    rmse = sqrt(mean((detec_interp_valid - annot_fHR_valid).^2, 'omitnan'));
    mae = mean(abs (detec_interp_valid - annot_fHR_valid), 'omitnan');
    medae = median(abs(detec_interp_valid - annot_fHR_valid), 'omitnan');
    if numel(annot_fHR_valid) > 1
        rho_s = corr(detec_interp_valid(:), annot_fHR_valid(:), 'Type','Spearman', 'Rows','complete');
    else
        rho_s = NaN;
    end
    bias_med = median(d, 'omitnan');
    
    rmse_all(i) = rmse;
    mae_all(i) = mae;
    medae_all(i) = medae;
    spearman_all(i) = rho_s;
    bias_med_all(i) = bias_med;
    
    figure('Name', sprintf('Record %s', segment_labels{i}));
    subplot(2,1,1); hold on;
    plot(t_annot, annot_fHR,     'b', 'LineWidth', 1, 'DisplayName', 'Reference (annotated fHR)');
    plot(t_annot, detec_interp,  'r', 'LineWidth', 1, 'DisplayName', 'Detected fHR');
    hold off; grid on; legend('Location','best');
    xlabel('Time (s)'); ylabel('fHR (bpm)');
    title(sprintf('Record %s', segment_labels{i}));
    
    subplot(2,1,2);
    plot(t_detec_valid, diff_signal, 'k', 'LineWidth', 1);
    grid on; xlabel('Time (s)'); ylabel('Absolute error (bpm)');
    title(sprintf('Record %s - Absolute error', segment_labels{i}));
    
    ALL_annot = [ALL_annot, annot_fHR_valid(:)'];       
    ALL_detec = [ALL_detec, detec_interp_valid(:)'];   
    
    t_valid_shifted = t_detec_valid + total_time;
    time_concat = [time_concat, t_valid_shifted(:)'];
    total_time = total_time + 1200; % 20 minutes shift per record
end

disp('---------------------------------------------');
disp('Results:');
for i = 1:12
    
    fprintf(['Record %s: RMSE = %.2f bpm | MAE = %.2f | MedAE = %.2f | Bias_med = %.2f bpm | ', ...
             'Rho_s = %.2f \n'], ...
            segment_labels{i}, ...
            rmse_all(i), mae_all(i), medae_all(i), bias_med_all(i), spearman_all(i));
end
disp('---------------------------------------------');

valid_all = isfinite(ALL_annot) & isfinite(ALL_detec);
ALL_annot_valid = ALL_annot(valid_all);
ALL_detec_valid = ALL_detec(valid_all);
time_concat_valid = time_concat(valid_all); 

d_all = ALL_detec_valid - ALL_annot_valid;
diff_all = abs(d_all);
N_ds = numel(ALL_annot_valid);

rmse_ds = sqrt(mean((ALL_detec_valid - ALL_annot_valid).^2, 'omitnan'));
mae_ds = mean(abs (ALL_detec_valid - ALL_annot_valid), 'omitnan');
medae_ds = median(abs(ALL_detec_valid - ALL_annot_valid), 'omitnan');
rho_ds = corr(ALL_detec_valid(:), ALL_annot_valid(:), 'Type','Spearman', 'Rows','complete');
bias_ds = median(d_all, 'omitnan');


fprintf(['ALL: N=%d, Duration_sum=%.1f s | RMSE=%.2f | MAE=%.2f | MedAE=%.2f | Bias_med=%.2f | ', ...
         'Rho_s=%.2f \n'], ...
         N_ds, nansum(dur_all), rmse_ds, mae_ds, medae_ds, bias_ds, rho_ds);
% VISUALIZATION
figure();
hold on; 
plot(time_concat_valid / 60, ALL_detec_valid, 'g', 'LineWidth', 1, 'DisplayName', 'fHR from detections');
plot(time_concat_valid / 60, ALL_annot_valid, 'b', 'LineWidth', 1, 'DisplayName', 'fHR from annotations (reference)');
xticks(0:20:240);
xlim([0, 240]);
arrow_y = max([ALL_detec_valid, ALL_annot_valid]) + 3;
f_arrow = @(x) arrow_y;
ax = gca;
for i = 1:length(segment_labels)
    x_start = (i-1) * segment_duration_min;
    x_end   = i * segment_duration_min;
    x_range = [x_start, x_end];
    
    createDoubleArrowAnnotation(ax, f_arrow, x_range);
    createTextboxAnnotation(ax, f_arrow, x_range, segment_labels{i});
end
hold off;
fontsize(35,"points");
xlabel('Time (min)');
ylabel('Fetal heart rate (bpm)');
legend(Orientation="horizontal");
fontname("Times New Roman");
grid on;
box on;

figure();
plot(time_concat_valid / 60, diff_all, 'k', 'LineWidth', 1);
hold on;
xticks(0:20:240);
xlim([0 240]);
ax = gca;
arrow_y_diff = max(diff_all) + 6.5;
for i = 1:length(segment_labels)
    x1 = (i-1) * segment_duration_min;
    x2 = i * segment_duration_min;
    x_range = [x1, x2];
    createDoubleArrowAnnotation(ax, @(x) arrow_y_diff, x_range);
    createTextboxAnnotation(ax, @(x) arrow_y_diff, x_range, segment_labels{i});
end
fontsize(35,"points");
xlabel('Time (min)');
ylabel('Absolute Error (bpm)');
fontname("Times New Roman");
grid on;
box on;
hold off;

%% SAVE 
T = table( ...
    string(segment_labels(:)), ...
    annotfile, detecfile, ...
    N_all, dur_all, ...
    rmse_all, mae_all, medae_all, bias_med_all, spearman_all, ...
    'VariableNames', { ...
        'Record', ...
        'fHR_annot_file', 'fHR_detec_file', ...
        'N', 'Duration_s', ...
        'RMSE', 'MAE', 'MedAE', 'Bias_med', 'Rho_s'} ...
);

T_all = table( ...
    "ALL", string(missing), string(missing), ...
    N_ds, nansum(dur_all), ...
    rmse_ds, mae_ds, medae_ds, bias_ds, rho_ds, ...
    'VariableNames', T.Properties.VariableNames ...
);

[ofile, opath] = uiputfile('results_fHR_annot_detec.xlsx', 'Save the table as:');
if isequal(ofile,0) || isequal(opath,0)
    disp('Save was canceled.');
else
    out_xlsx = fullfile(opath, ofile);
    try
       writetable(T, out_xlsx, 'FileType','spreadsheet', 'Sheet','PerSegment');
       writetable(T_all, out_xlsx, 'FileType','spreadsheet', 'Sheet','Dataset_ALL');
       disp(['Table saved to: ', out_xlsx]);
    catch 
       warning('Save failed. Please ensure the Excel file is not currently open.');
    end
end