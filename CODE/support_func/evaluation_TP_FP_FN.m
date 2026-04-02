
function [ACC,SE,PPV,F1,TP,FP,FN]=evaluation_TP_FP_FN(qrs_ref,qrs_test,fs,win)
% Inputs
%  fQRS_ref:       fQRS from annotations
%  fQRS_test:      fQRS from the tested algorithm
%  fs:            Sampling frequency (Hz)
%  win:           Interval for TP detection (s)

if nargin<4
    win=0.05;
end

if size(qrs_ref,2) > size(qrs_ref,1)
    qrs_ref=qrs_ref';
end

if size(qrs_test,2) > size(qrs_test,1)
    qrs_test=qrs_test';
end

win=win*fs;

[IndMatch,Dist]=dsearchn(qrs_ref,qrs_test); 
IndMatchInWindow=IndMatch(Dist<win); 
NB_MATCH_UNIQUE=length(unique(IndMatchInWindow)); 

TP=NB_MATCH_UNIQUE; 
FN=length(qrs_ref)-TP; 
FP=length(qrs_test)-TP; 


ACC=round(((TP/(TP+FN+FP))*100),2);
SE=round(((TP/(TP+FN))*100),2);
PPV=round(((TP/(FP+TP))*100),2);
F1=round((2*SE*PPV/(SE+PPV)),2);