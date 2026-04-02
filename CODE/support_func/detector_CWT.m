function [QRS]=detector_CWT(ECG,fs,l)

ts=1/fs;
%lim between two peak
lim = ceil(l*fs);
scales=1:5;
coefs = cwt(ECG,scales,'gaus1');

[max_mod,max_loc]=findpeaks(coefs(5,:),'MINPEAKDISTANCE',lim);

[min_mod,min_loc]=findpeaks(-1*coefs(5,:),'MINPEAKDISTANCE',lim);



if(length(coefs)*ts<5)
    TRH_max=0.4*max(coefs(5,:));
    TRH_min=0.4*max(-1*coefs(5,:));
    [~,~,noise_max] = find(coefs(5,:)<TRH_max,1,'first');
    [~,~,noise_min] = find(coefs(5,:)<TRH_min,1,'first');
    [~,~,signal_max] = find(coefs(5,:)>TRH_max,1,'first');
    [~,~,signal_min] = find(coefs(5,:)>TRH_min,1,'first');
else TRH_max=0.4*max(coefs(5:ceil(4*fs)));
    TRH_min=0.4*max(-1*coefs(5:ceil(4*fs)));
    [~,~,noise_max] = find(coefs(5:ceil(4*fs))<TRH_max,1,'first');
    [~,~,noise_min] = find(coefs(5:ceil(4*fs))<TRH_min,1,'first');
    [~,~,signal_max] = find(coefs(5:ceil(4*fs))<TRH_max,1,'first');
    [~,~,signal_min] = find(coefs(5:ceil(4*fs))<TRH_min,1,'first');
end
n=1;
modulusMax(n,n)=0;
for i=1:length(max_mod)
    THR_max=noise_max+0.25*(signal_max-noise_max);
    if(max_mod(i)>TRH_max)
        modulusMax(1,n)=max_mod(i);
        modulusMax(2,n)=max_loc(i);
        n=n+1;
        signal_max=0.125*max_mod(i)+0.875*signal_max;
    else noise_max=0.125*max_mod(i)+0.875*signal_max;
    end
end
n=1;
modulusMin(n,n)=0;
for i=1:length(min_mod)
    THR_min=noise_min+0.25*(signal_min-noise_min);
    if(min_mod(i)>TRH_min)
        modulusMin(1,n)=min_mod(i);
        modulusMin(2,n)=min_loc(i);
        n=n+1;
        signal_min=0.125*min_mod(i)+0.875*signal_min;
    else noise_min=0.125*min_mod(i)+0.875*signal_min;
    end
end



n=1;
modulusPair(n,n)=0;
for i=1:length(modulusMax)
    [~,ind]=min(abs(modulusMin(2,:)-modulusMax(2,i)));
    if(abs(modulusMin(2,ind)-modulusMax(2,i))<ceil(0.120*fs))
        modulusPair(1,n)=modulusMin(2,ind);
        modulusPair(2,n)=modulusMax(2,i);
        n=n+1;
    end
end

QRS=java.util.LinkedList;
for i=1:length(modulusPair)
    indice=find(((diff(sign(coefs(5,min([modulusPair(1,i) modulusPair(2,i)]):max([modulusPair(1,i) modulusPair(2,i)]))))<0)| (diff(sign(coefs(5,min([modulusPair(1,i) modulusPair(2,i)]):max([modulusPair(1,i) modulusPair(2,i)]))))>0)),1,'first')+min([modulusPair(1,i) modulusPair(2,i)]);
    QRS.add(indice);
end
QRS=cell2mat(cell(QRS.toArray(QRS)));
QRS=QRS';
end
