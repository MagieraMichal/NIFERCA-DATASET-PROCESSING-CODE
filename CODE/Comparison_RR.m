clc; clear all; close all;

fs = 500;        %sampling frequency         
win = 0.05;      % Tolerance for proximity to reference (s)
tol_samp = max(1, round(win * fs));

disp('Select 1 reference file (containing QRS):');
[ref_f, ref_p] = uigetfile('*.mat', 'Select reference file');
if isequal(ref_f, 0)
    error('No reference file was selected.');
end

disp('Select 1 file with detected fQRS (structure fQRS_struct):');
[det_f, det_p] = uigetfile('*.mat', 'Select detected file');
if isequal(det_f, 0)
    error('No file with detections was selected.');
end


%columns = {'Channel Number','N_ref','TP','FP','FN','ACC','SE','PPV','F1'};
columns = {'Channel Number','N_ref','TP','FP','FN','F1'};
annot = load(fullfile(ref_p, ref_f));
if ~isfield(annot, 'QRS')
    error('File %s does not contain the QRS variable.', ref_f);
end

QRS_annot = double(annot.QRS(1,:));
if size(annot.QRS,1) >= 2
    labels_annot = double(annot.QRS(2,:)); 
else
    labels_annot = ones(1, numel(QRS_annot)); 
end

detected = load(fullfile(det_p, det_f));
if ~isfield(detected, 'fQRS_detected')
    error('File %s does not contain the fQRS_detected structure.', det_f);
end
QRS_detected = detected.fQRS_detected; %based on the variable, could be mQRS_detected

eval_modes = {'noLabels','labels'};
for mode_i = 1:numel(eval_modes)
    mode = eval_modes{mode_i};
    results_table = cell(12, numel(columns));
    
    for ch = 1:12
        field_name = sprintf('QRS_%d', ch);
        if ~isfield(QRS_detected, field_name)
            continue;
        end
        QRS_detect_all = double(QRS_detected.(field_name)(:).'); 
        
        if strcmp(mode,'noLabels')
            QRS_annot_eval = QRS_annot;      
            QRS_detect_eval = QRS_detect_all;     
        else 
            QRS_annot_eval = QRS_annot(labels_annot == 1);
            zero_refs = QRS_annot(labels_annot == 0);
            if ~isempty(zero_refs) && ~isempty(QRS_detect_all)
                remove_det = false(size(QRS_detect_all));
                for z = 1:numel(zero_refs)
                    remove_det = remove_det | (abs(QRS_detect_all - zero_refs(z)) <= tol_samp);
                end
                QRS_detect_eval = QRS_detect_all(~remove_det);
            else
                QRS_detect_eval = QRS_detect_all;
            end
        end
        
        N_ref = numel(QRS_annot_eval);
       
        
        if size(QRS_annot_eval,2) > size(QRS_annot_eval,1)
            QRS_annot_eval = QRS_annot_eval';
        end
        if size(QRS_detect_eval,2) > size(QRS_detect_eval,1)
            QRS_detect_eval = QRS_detect_eval';
        end

        %win=win*fs;
        [IndMatch,Dist] = dsearchn(QRS_annot_eval, QRS_detect_eval); 
        IndMatchInWindow = IndMatch(Dist < tol_samp); 
        NB_MATCH_UNIQUE = length(unique(IndMatchInWindow)); 
        TP = NB_MATCH_UNIQUE; 
        FN = length(QRS_annot_eval) - TP; 
        FP = length(QRS_detect_eval) - TP; 
        
        ACC = round(((TP/(TP+FN+FP))*100), 2);
        SE = round(((TP/(TP+FN))*100), 2);
        PPV = round(((TP/(FP+TP))*100), 2);
        F1 = round((2*SE*PPV/(SE+PPV)), 2);
        
        col = 1;
        results_table{ch, col} = ch;     col = col+1;
        results_table{ch, col} = N_ref;  col = col+1;
        results_table{ch, col} = TP;     col = col+1;
        results_table{ch, col} = FP;     col = col+1;
        results_table{ch, col} = FN;     col = col+1;
        results_table{ch, col} = F1;
        %results_table{ch, col} = ACC;   col = col+1;
        %results_table{ch, col} = SE;    col = col+1;
        %results_table{ch, col} = PPV;   col = col+1;
        
    end
    
    nonempty_rows = ~cellfun(@isempty, results_table(:, 1));
    results_table = results_table(nonempty_rows, :);
    
    [~, base_name, ~] = fileparts(ref_f);
    if strcmp(mode, 'labels')
        out_filename = fullfile(ref_p, sprintf('F1_zeros_%s.xlsx', base_name));
    else
        out_filename = fullfile(ref_p, sprintf('F1_%s.xlsx', base_name));
    end
    
    writecell(columns, out_filename, 'Sheet', 1, 'Range', 'A1');
    writecell(results_table, out_filename, 'Sheet', 1, 'Range', 'A2');
    
    fprintf('Results saved to: %s\n', out_filename);
end
disp('Done!');