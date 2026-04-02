
clc; clear all; %close all;

leadtoplot = 2; % Select the lead for plot (1-12)

[ecgFile, ecgPath] = uigetfile('*.mat','Select .m file with fECG signal.');
if isequal(ecgFile,0), error('Canceled.'); end
fecg = load(fullfile(ecgPath, ecgFile));


if isfield(fecg,'fECG') 
    
    temp_length = length(fecg.fECG.fECG_1);
    fECG = zeros(12, temp_length);
    for i = 1:12
        field_name = sprintf('fECG_%d', i);
        fECG(i, :) = fecg.fECG.(field_name);
    end
end
% -------------------------

fs = 500; % sampling frequency
N = size(fECG,2);
t = (0:N-1)/fs;

[annFile, annPath] = uigetfile('*.mat','Select the m-file with annotations (QRS).');
if isequal(annFile,0), error('Loading was canceled.'); end
annotation = load(fullfile(annPath, annFile));

if isfield(annotation,'QRS')
    QRS = annotation.QRS; 
else
    error('File has different variable.');
end

annot = QRS(1,:);      % samples (data)
labels = QRS(2,:);   % certainity system (0/1)
y = fECG(leadtoplot,:);
annot = QRS_max(y,annot,fs,0.05,0);

figure('Color','w');
plot(t,y,'k-', 'LineWidth', 1); hold on; grid on;
title(sprintf('fECG with annotations - Record 3, lead %d ',leadtoplot),'Interpreter','none');
xlabel('Time (s)'); ylabel('Amplitude (μV)');
xlim([490 510]);
ylim([-63 63]);

t_ann = (annot-1)/fs;
y_ann = y(annot);

plot(t_ann(labels==1), y_ann(labels==1), 'b*', 'MarkerSize', 12, 'DisplayName','Correct'); %certain annotations
plot(t_ann(labels==0), y_ann(labels==0), 'r*', 'MarkerSize', 12, 'DisplayName','Uncertain'); %uncertain annotations
legend('fECG','Correct fQRS','Uncertain fQRS', 'Orientation','horizontal');

%fontname("Times New Roman");
%fontsize(30,"points");