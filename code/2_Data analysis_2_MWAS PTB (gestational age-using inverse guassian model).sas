%let path=C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\DataAnalysis_2_Metabolome_PTB\SASdata;
LIBNAME atlaa "C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\DataAnalysis_2_Metabolome_PTB\SASdata";

/*-------InvG for linear model (visit 1st or 2nd)---------------------------------------------------*/

/*ODS OUTPUT ParameterEstimates = _TMP;*/
/**-Test InvG linear models for individual metabolite------------;*/
/*PROC GENMOD DATA=MG_C18_V1;*/
/*    CLASS visit infant_sex tam_comb Education_3_level; /* Specify the grouping variable */*/
/*    MODEL birthga = V21*/
/*		gasamp1_wk_10 infant_sex age_enrollment firstprenatalbmi*/
/*		TAM_comb Education_3_level*/
/*		/ DIST=IGAUSSIAN LINK=LOG; /* Inverse Gaussian with log link */*/
/*RUN;*/


/*%BLK_DF(OUT_BIRTHGA_C18_V1);*/
/*%LET DF=MG_C18_V1;*/
/*%LET META=V21;*/
/*%LET OUTCOME=BIRTHGA;*/
/*%LET OUTDF=OUT_BIRTHGA_C18_V1;*/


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

/*----------c18------------*/
/*create metabolites list*/
DATA VARLIST;
DO i = 1 TO 11900; *11900 in total for c18 column;
	MNAME = CAT('V', i);
  OUTPUT;
END;
RUN;

/*-----visit 1st-----*/
DATA MG_C18_V1;
	SET ATLAA.MG_C18;
	IF VISIT=1;
RUN;
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_birthga_c18_v1))'); 
   CALL EXECUTE('%NRSTR(%PctCg_genmod(MG_C18_V1,'||MNAME||',BIRTHGA, 1, ATLAA.Out_birthga_c18_v1))'); *ATLAA.Out_birthga_c18_v1;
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
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_birthga_c18_v2))'); 
   CALL EXECUTE('%NRSTR(%PctCg_genmod(MG_C18_V2,'||MNAME||',BIRTHGA, 2, ATLAA.Out_birthga_c18_v2))'); 
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */
/*-------export-----------*/
/*export--v1*/
PROC EXPORT DATA=ATLAA.Out_birthga_c18_v1
    OUTFILE="&path.\MWAS_birthga_v1_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;
/*export--v2 */
PROC EXPORT DATA=ATLAA.Out_birthga_c18_v2
    OUTFILE="&path.\MWAS_birthga_v2_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*----------hilic------------*/
/*create metabolites list*/
DATA VARLIST;
DO i = 1 TO 13614; *13614 in total for HILIC column;
	MNAME = CAT('V', i);
  OUTPUT;
END;
RUN;

/*-----visit 1st-----*/
DATA MG_HILIC_V1;
	SET ATLAA.MG_HILIC;
	IF VISIT=1;
RUN;
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_birthga_hilic_v1))'); 
   CALL EXECUTE('%NRSTR(%PctCg_genmod(MG_HILIC_V1,'||MNAME||',BIRTHGA, ATLAA.Out_birthga_hilic_v1))'); 
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */

/*------visit 2nd------*/
DATA MG_HILIC_V2;
	SET ATLAA.MG_HILIC;
	IF VISIT=2;
	TMPVAR=INPUT(GASAMP2_WK_10, 8.);
	DROP GASAMP2_WK_10;
	RENAME TMPVAR=GASAMP2_WK_10;
RUN;
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_birthga_hilic_v2))'); 
   CALL EXECUTE('%NRSTR(%PctCg_genmod(MG_HILIC_V2,'||MNAME||',BIRTHGA, 2, ATLAA.Out_birthga_hilic_v2))'); 
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */

/*-------export-----------*/
/*export--v1*/
PROC EXPORT DATA=ATLAA.Out_birthga_hilic_v1
    OUTFILE="&path.\MWAS_birthga_v1_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;
/*export--v2 */
PROC EXPORT DATA=ATLAA.Out_birthga_hilic_v2
    OUTFILE="&path.\MWAS_birthga_v2_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

