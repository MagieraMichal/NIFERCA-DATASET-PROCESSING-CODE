function [fECG,temp]=sequential_analysis(mQRS_ref,input_signal,number_of_mQRS,fs)
% mQRS: mQRS positions
% aECG: matrix
% number_of_mQRS: number of mQRS used to create teplate
% fs: sampling frequency

total_number_of_mQRS=length(mQRS_ref);
temp=zeros(1,length(input_signal));
start=ceil(0.25*fs)-1;
stop=floor(0.45*fs);
ecg_buff=zeros(start+1+stop,number_of_mQRS);

% template creation
indMQRSpeaks=find(mQRS_ref>start);
for i=1:number_of_mQRS
    peak_nb=mQRS_ref(indMQRSpeaks(i+1));
    ecg_buff(:,i)=input_signal(peak_nb-start:peak_nb+stop)';
end
TECG=median(ecg_buff,2);

%signal composed of templates creation
for i=1:total_number_of_mQRS
    if mQRS_ref(i)>start && length(input_signal)-mQRS_ref(i)>stop
%         temp(mQRS(i)-start:mQRS(i)+stop) = TECG'; % original basic template
        M=zeros(length(TECG),3);
         M(1:round(0.2*fs),1)=TECG(1:start-round(0.05*fs)+1);
% M(1:min(round(0.2*fs), length(TECG)),1) = TECG(1:min(start-round(0.05*fs)+1, length(TECG)));

        M(round(0.2*fs)+1:round(0.3*fs),2)=TECG(start-round(0.05*fs)+2:start+round(0.05*fs)+1);
        M(round(0.3*fs)+1:end,3)=TECG(start+2+round(0.05*fs):start+1+stop);
            
        a=(M'*M)\M'*input_signal(mQRS_ref(i)-start:mQRS_ref(i)+stop)'; 
        temp(mQRS_ref(i)-start:mQRS_ref(i)+stop)=a(1)*M(:,1)'+a(2)*M(:,2)'+a(3)*M(:,3)';
    elseif mQRS_ref(i)<=start
        n = length(temp(1:mQRS_ref(i)+stop));
        m = length(TECG);
        temp(1:mQRS_ref(i)+stop+1) = TECG(m-n:end);
    elseif length(input_signal)-mQRS_ref(i)<stop
        temp(mQRS_ref(i)-start:end) = TECG(1:length(temp(mQRS_ref(i)-start:end)));
    end
end

fECG=input_signal-temp; % mECG elimination
end
