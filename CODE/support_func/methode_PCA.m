function [PCA]=methode_PCA(data)


PCA1=mean(data,2); 
PCA1=bsxfun(@minus,data,PCA1); 

[U,~,~] =svd(PCA1,'econ'); 
PCA=U'*PCA1; 


end

