function [QRS]=QRS_max(signal,QRS,fs,limit)

if nargin==3
    limit=0.05;
end

for i=1:length(QRS)
    if (QRS(i)-ceil(limit*fs) < 1)
         [~,idx]=max(signal(1:QRS(i)+ceil(limit*fs)));
         QRS(i)=idx;
         if QRS(i) < 1
             QRS(i)=1;
         end
    elseif (QRS(i)+ceil(limit*fs) > length(signal))
         [~,idx]=max(signal(QRS(i)-ceil(limit*fs):end));
         QRS(i)=idx+QRS(i)-ceil(limit*fs)-1;
         if QRS(i) > length(signal)
             QRS(i)=length(signal);
         end
    else
        if max(signal(QRS(i)-ceil(limit*fs):QRS(i)+ceil(limit*fs))) ~= signal(QRS(i))
            [~,idx]=max(signal(QRS(i)-ceil(limit*fs):QRS(i)+ceil(limit*fs)));
            QRS(i)=idx+QRS(i)-ceil(limit*fs)-1;
        end
    end
end
end