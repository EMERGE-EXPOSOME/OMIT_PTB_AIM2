%let path=C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\1_Internal_validation\SAS_part\2017y;
LIBNAME atlaa "C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\1_Internal_validation\SAS_part\2017y";

/******IMPORT DATA**************/
/*proc import datafile="C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\1_Internal_validation\SAS_part\Data_for_SAS_v1.csv"*/
/*	out=atlaa.dataV1*/
/*	dbms=csv*/
/*	replace;*/
/*run;*/
/*proc import datafile="C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\1_Internal_validation\SAS_part\Data_for_SAS_v2.csv"*/
/*	out=atlaa.dataV2*/
/*	dbms=csv*/
/*	replace;*/
/*run;*/
/*proc import datafile="C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\1_Internal_validation\SAS_part\Pairs_for_SAS.csv"*/
/*	out=atlaa.dict*/
/*	dbms=csv*/
/*	replace;*/
/*run;*/

/*-------InvG for linear model (visit 1st or 2nd)---------------------------------------------------*/
%LET DF=atlaa.datav1;
%LET META=V6;
%LET OUTCOME=BIRTHGA;
%LET VISIT=1;
%LET OUTDF=OUT_BIRTHGA_V1;


/**********macro for extracting modeling results******/
/*---macro1: create blank dataset---*/
*macro parameters@F
	NAME@F name of blank dataset;
%MACRO BLK_DF(NAME);
DATA &NAME.;
  LENGTH Components $8. cPctCg 8. LCL_c 8. UCL_c 8. tvalue_c 8. Pvalue_c 8. cPctCg_CI $29.
                        aPctCg 8. LCL_a 8. UCL_a 8. tvalue_a 8. Pvalue_a 8. aPctCg_CI $29.;
RUN;
%MEND BLK_DF;

/*---macro2:extract PctCg, LCL, UCL, Pvalue for each metabolite---*/
*macro parameters@F
DF@Fname of input dataset
META@Fmetabolites
OUTCOME: name of Y variable used
OUTDF@Fname of output dataset;
%MACRO PctCg_genmod(DF, META, OUTCOME, VISIT, OUTDF);
/*part1: estimate aPctCg*/
ODS OUTPUT ParameterEstimates = _TMP;
*-Test InvG linear models for individual metabolite------------;
PROC GENMOD DATA=&DF.;
    CLASS visit infant_sex tam_comb Education_3_level; /* Specify the grouping variable */
    MODEL &OUTCOME. = &META.
		gasamp&VISIT._wk_10 infant_sex age_enrollment firstprenatalbmi
		TAM_comb Education_3_level
		/ DIST=IGAUSSIAN LINK=LOG; /* Inverse Gaussian with log link */
RUN;
DATA _TMP;
  SET _TMP;
  IF SCAN(PARAMETER, 1, " ")="&META.";
  Components = "&META.";
  aPctCg=(exp(estimate)-1)*100;
  LCL_a=(exp(LowerWaldCL)-1)*100;
  UCL_a=(exp(UpperWaldCL)-1)*100;
  tvalue_a=ChiSq;
  Pvalue_a=ProbChiSq;
  aPctCg_CI=COMPRESS(PUT(aPctCg, 8.2)) || ' (' ||COMPRESS(PUT(LCL_a, 8.2)) ||', '||COMPRESS(PUT(UCL_a, 8.2))||')';
  KEEP Components aPctCg LCL_a UCL_a tvalue_a Pvalue_a aPctCg_CI;
RUN;
/*part2: estimate cPctCg*/
ODS OUTPUT ParameterEstimates=_TMP2;
PROC GENMOD DATA=&DF.;
    CLASS visit infant_sex tam_comb Education_3_level;
    MODEL &OUTCOME. = &META.
	  /CL DIST=IGAUSSIAN LINK=LOG; /* Inverse Gaussian with log link */
RUN;
DATA _TMP2;
  SET _TMP2;
  IF SCAN(PARAMETER, 1, " ")="&META.";
  Components = "&META.";
  cPctCg=(exp(estimate)-1)*100;
  LCL_c=(exp(LowerWaldCL)-1)*100;
  UCL_c=(exp(UpperWaldCL)-1)*100;
  tvalue_c=ChiSq;
  Pvalue_c=ProbChiSq;
  cPctCg_CI=COMPRESS(PUT(cPctCg, 8.2)) || ' (' ||COMPRESS(PUT(LCL_c, 8.2)) ||', '||COMPRESS(PUT(UCL_c, 8.2))||')';
  KEEP Components cPctCg LCL_c UCL_c tvalue_c Pvalue_c cPctCg_CI;
RUN;
/*part3: Merge ORs together*/
DATA _TMP3;
    MERGE _TMP2 _TMP;
RUN;
/*part4: Iteration the results of different metabolites*/
DATA &OUTDF.;
  SET &OUTDF. _TMP3;
RUN;
/*part5: Delete useless datasets to clean storage*/
PROC DELETE DATA=_TMP _TMP2 _TMP3;
RUN;
%MEND PctCg_genmod;
/*********macro end**********************************************/

/*-VISIT-1------*/
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v1" & OUTCOME = "birthga";
RUN;

/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_birthga_v1))'); 
   CALL EXECUTE('%NRSTR(%PctCg_genmod(atlaa.datav1,'||MEDIATOR||',BIRTHGA, 1, ATLAA.Out_birthga_v1))'); *ATLAA.Out_birthga_v1;
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */

/*------visit 2nd------*/
DATA MG_C18_V2;
	SET ATLAA.MG_C18;
	IF VISIT=2;
	TMPVAR=INPUT(GASAMP2_WK_10, 8.);
	DROP GASAMP2_WK_10;
	RENAME TMPVAR=GASAMP2_WK_10;
RUN;

DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v2" & OUTCOME = "birthga";
RUN;
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_birthga_v2))'); 
   CALL EXECUTE('%NRSTR(%PctCg_genmod(atlaa.datav2,'||MEDIATOR||',BIRTHGA, 2, ATLAA.Out_birthga_v2))'); 
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */
/*-------export-----------*/
DATA TMP1;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_birthga_v1;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v1";
	OUTCOME = "birthga";
RUN;
DATA TMP2;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_birthga_v2;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v2";
	OUTCOME = "birthga";
RUN;
DATA ATLAA.BIRTHGA;
	SET TMP1 TMP2;
RUN;
/*export*/
PROC EXPORT DATA=ATLAA.birthga
    OUTFILE="&path.\1_MWAS_birthga_2017y.csv"
    DBMS=csv
    REPLACE;
RUN;
