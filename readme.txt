CODES FOR NIFERCA DATASET ANALYSIS. 

X = number of record (1-12).


MAIN CODE FILES (1.-8.)
-----------------------
1. Preprocessing.m

– MATLAB script for aECG preprocessing and visualization.
– USES raw aECG data (aECG_raw_X.mat) as input. Originally stored (12x603500) with variable aECG_raw.
– PROVIDES basic filtering (bandstop, bandpass, isoline correction, signal trimming). Used trimming times are described within Trim_and_filtration_parameters.xlsx table. Files could be saved without other filtration.
– PROVIDES optional interactive periodic noise filtration. Used channels with this filtration to generate aECG_filtered_X.mat signals are described within "Trim_and_filtration_parameters.xlsx" table.
– RESULTING, filtered aECG signal can be saved – aECG_filtered_X.mat (12x600000, variable aECG_filtered).
----------------–
2. Extraction.m

- MATLAB script for fECG extraction, mQRS and fQRS detection
– USES filtered aECG signals (aECG_filtered_X.mat) as input. Stored as 12x600000 with variable aECG_filtered.
– PROVIDES extraction of fECG from aECG data using SA algorithm.
– PROVIDES mQRS and fQRS detection using CWT detector.
– RESULTING outputs could be saved –  extracted fECG_X.mat (1x1 struct named fECG with 12 fields named as fECG_X, 1x600000), detected mQRS_detected_X.mat (1x1 struct named mQRS_detected with 12 fields named as QRS_X, 1xN) or fQRS_detected_X.mat (1x1 struct named fQRS_detected with 12 fields named as QRS_X, 1xN). Where N is based on the number of detected R-peak positions.
-----------------------–
3. Annotation_plotter.m

– MATLAB script for annotation visualization. 
– USES selected channel of extracted fECG_X.mat (1x1 struct named fECG with 12 fields named as fECG_X, 1x600000) as first input and annotated R-peaks (fQRS_X.mat), stored as 2xN with variable QRS, where N is based on number of annotated points, 1 row is the position, row 2 is the certainty system (0/1) as second input.
--------------------
4. Comparison_RR.m

– MATLAB script for R–peaks detection accuracy evaluation.
– USES annotated R–peaks for each record (fQRS_X.mat) as first input. Stored as 2xN with variable QRS, where N is based on number of annotated points, 1 row is the position, row 2 is the certainty system (0/1).
– USES detected R–peaks (fQRS_detected_X.mat) as secondary input. Stored as 1x1 struct named fQRS_detected with 12 fields named as QRS_X, 1xN).
– PROVIDES comparison of these 2 inputs, it compares the annotations (with and without certainty system) with each of the 12 channels and their detected R-peaks positions, using defined metrics.
– RESULTING outputs are saved as excel tables F1_zeros_fQRS_X.xlsx (used certainty system) and F1_fQRS_X.xlsx (without the use of certainty system) with column names 'Channel Number','N_ref','TP','FP','FN','F1'.
------------------------------
5. Detected_fHR_calculation.m

– MATLAB script for fHR signal calculation.
– USES detected fQRS (fQRS_detected_X.mat) as input. Stored as 1x1 struct named as fQRS_detected with 12 fields named as QRS_X, 1xN (N is based on number of detections).
– ! For fHR calculation IT IS RECOMMENDED to choose the best performing channel of fQRS_detected_X.mat from Comparison_RR.m output!
– PROVIDES filtered fHR trace calculated from chosen channel with detected fQRS.
– RESULTING fHR signal could be saved – fECG_fHR_detected_X.mat (2xN, variable fECG_fHR_detected).
--------------------------
6. CTG_digitalization.py

– Python script for digitalization of the original fHR trace from paper form CTG scan.
– USES focused area of interest from original scan (CTG_focused_X.png) and created binary mask of it (CTG_binary_X.png) as inputs.
– PROVIDES digitalization of the binary image based on interactive selection of the defined values of bpm using the original scan.
– RESULTING fHR signal is stored as CSV file (CTG_digital_X.csv) with column names 'X' and 'Y', where X is time axis and Y is the data.
-------------------------
7. CTG_synchronization.m

– MATLAB script for calculating fHR from annotated R-peaks of fECG and synchronization of digitalized CTG.
– USES annotated R-peaks (fQRS_X.mat) as first input, stored as 2xN with variable QRS, where N is based on number of annotated points, without the certainty (0/1) system (first row only).
– USES digitalized fHR signal from CTG as second input, stored as CSV file (CTG_digital_X.csv) with column names 'X' and 'Y', where X is time axis and Y is the data.
– PROVIDES interactive point to point based synchronization. First select 1 point from fECG based signal, then select corresponding point from CTG based signal. After selecting sufficient number of equivalent points, pressing enter ends the selection.
– RESULTING synchronized fHR data could be saved – CTG_sync_X.mat (2xN, CTG_sync variable) and fECG_fHR_annotation_X.mat (2xN, variable fECG_fHR_annotation).
--------------------
8. Comparison_fHR.m

– MATLAB script for fHR comparison and visualization.
– USES fHR traces calculated from annotated fQRS (fECG_fHR_annotation_X.mat, 2xN, variable fECG_fHR_annotation) as first input. Uses digitalized and synchronized fHR traces from CTG (CTG_digital_X.csv, with column names 'X' and 'Y', where X is time axis and Y is the data) as second input.
– USES fHR traces calculated from annotated fQRS (fECG_fHR_annotation_X.mat, 2xN, variable fECG_fHR_annotation) as first input. Uses calculated fHR signals from detected fQRS (fECG_fHR_detected_X.mat, 2xN, variable fECG_fHR_detected) as second input.
– SCRIPT WORKS FOR 12 AND 12 fHR SIGNAL COMPARISON AT ONES.
– PROVIDES comparison using defined quantitative metrics and visualization of both compared fHR traces with visualization of absolute error.
– RESULTING outputs could be saved as excel tables (results_fHR_annot_CTG.xlsx or results_fHR_annot_detec.xlsx) with columns names 'Record','fHR_annot_file', 'fHR_detec_file' or 'fHR_CTG_file', 'N','Duration_s', 'RMSE', 'MAE', 'MedAE', 'Rho_s', 'Bias_med'.

-----------------------------------
SUPPLEMENTARY FUNCTIONS AND MATERIALS

– ALL following functions from "func" folder are correctly used within the MAIN CODE FILES (1.-8) with the right input values:

	– mQRS_annotation.m. – combines methode_PCA.m and detector_CWT.m for maternal R-peaks 		detection to perform sequential_analysis.m (template subtraction).
 
	– methode_PCA.m – principal component analysis script.

	– correct_polarity.m – supplementary function to maximize the accuracy of mQRS detection 	(ensures the right polarity of the signal).

	– QRS_max.m – supplementary function to maximize the accuracy of mQRS detection (pushes 	the position to right amplitude level).

	– detector_CWT.m – R-peak detector based on continuous wavelet transformation.

	– sequential_analysis.m – creates the mECG template using detected maternal R-peaks 
	positions and subtract it from filtered aECG, which results in fECG signal.

	– evaluation_TP_FP_FN.m – function for R-peak to R-peak comparison metrics calculation.

– Supplementary material "Trim_and_filtration_parameters.xlsx" includes parameters for correct signal trimming and originally filtered channels of each record (used in Preprocessing.m.).















