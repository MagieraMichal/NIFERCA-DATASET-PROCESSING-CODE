function QRS=mQRS_annotation(aECG,fs)

PCA=methode_PCA(aECG);

PC=1;
QRS_1_1=detector_CWT(PCA(PC,:),fs,0.2);
QRS_1_2=detector_CWT(-PCA(PC,:),fs,0.2);
if mean(PCA(PC,QRS_1_1)) > mean(-PCA(PC,QRS_1_2))
    QRS_1=QRS_1_1;
else
    QRS_1=QRS_1_2;
end

PC=2;
QRS_2_1=detector_CWT(PCA(PC,:),fs,0.2);
QRS_2_2=detector_CWT(-PCA(PC,:),fs,0.2);
if mean(PCA(PC,QRS_2_1)) > mean(-PCA(PC,QRS_2_2))
    QRS_2=QRS_2_1;
else
    QRS_2=QRS_2_2;
end

if length(QRS_1)<length(QRS_2)
    PC=1;
    QRS=QRS_1;
else
    PC=2;
    QRS=QRS_2;
end

end

