%let path=C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\DataAnalysis_2_Metabolome_PTB\SASdata;
LIBNAME atlaa "&path.";

/*Outcome var name list as below*/
	*   "AllPTBvsFullTerm"
			"AllPTBvsAllTerm"
			"SpPTBvsHealthyFullTerm"
			"SpPTBvsHealthyTerm")   ;

/*-------Logistic model with binomial(link="logit") (visit 1st or 2nd)---------------------*/


/*%BLK_DF(OUT_BIRTHGA_C18_V1);*/
/*%LET DF=MG_C18_V1;*/
/*%LET META=V21;*/
/*%LET OUTCOME=SpPTBvsHealthyFullTerm;*/
/*%LET VISIT=1;*/
/*%LET OUTDF=TEST;*/

/**********macro for extracting modeling results******/
/*---macro1: create blank dataset---*/
*macro parameters: 
	NAMEÅ: name of blank dataset;
%MACRO BLK_DF(NAME);
DATA &NAME.;
  LENGTH Components $8. cOR 8. LCL_c 8. UCL_c 8. tvalue_c 8. Pvalue_c 8. cOR_CI $29.
                        aOR 8. LCL_a 8. UCL_a 8. tvalue_a 8. Pvalue_a 8. aOR_CI $29.;
RUN;
%MEND BLK_DF;

/*---macro2:extract OR, LCL, UCL, Pvalue for each metabolite---*/
*macro parametersÅ:
DF: name of input dataset
METAÅ: metabolites
OUTCOME: name of Y variable used
VISIT: VISIT TIME (1 OR 2)
OUTDFÅ: name of output dataset;
%MACRO OR_LOGISTIC(DF, META, OUTCOME, OUTDF);
/*part1: estimate aOR*/
ODS OUTPUT ParameterEstimates = _TMP;
PROC GENMOD DATA=TMP;
    CLASS infant_sex tam_comb Education_3_level; /* Specify the grouping variable */
    MODEL &OUTCOME. = &META. gasamp&VISIT._wk_10
		infant_sex age_enrollment firstprenatalbmi
		TAM_comb Education_3_level
		/ DIST=BIN LINK=LOGIT; /* logistic model */
RUN;
DATA _TMP;
  SET _TMP;
  IF SCAN(PARAMETER, 1, " ")="&META.";
  Components = "&META.";
  aOR=exp(estimate);
  LCL_a=exp(LowerWaldCL);
  UCL_a=exp(UpperWaldCL);
  tvalue_a=ChiSq;
  Pvalue_a=ProbChiSq;
  aOR_CI=COMPRESS(PUT(aOR, 8.2)) || ' (' ||COMPRESS(PUT(LCL_a, 8.2)) ||', '||COMPRESS(PUT(UCL_a, 8.2))||')';
  KEEP Components aOR LCL_a UCL_a tvalue_a Pvalue_a aOR_CI;
RUN;
/*part2: estimate cOR*/
ODS OUTPUT ParameterEstimates=_TMP2;
PROC GENMOD DATA=TMP;
    CLASS infant_sex tam_comb Education_3_level; /* Specify the grouping variable */
    MODEL &OUTCOME. = &META. 
		/ DIST=BIN LINK=LOGIT; /* logistic model */
RUN;
DATA _TMP2;
  SET _TMP2;
  IF SCAN(PARAMETER, 1, " ")="&META.";
  Components = "&META.";
  cOR=exp(estimate);
  LCL_c=exp(LowerWaldCL);
  UCL_c=exp(UpperWaldCL);
  tvalue_c=ChiSq;
  Pvalue_c=ProbChiSq;
  cOR_CI=COMPRESS(PUT(cOR, 8.2)) || ' (' ||COMPRESS(PUT(LCL_c, 8.2)) ||', '||COMPRESS(PUT(UCL_c, 8.2))||')';
  KEEP Components cOR LCL_c UCL_c tvalue_c Pvalue_c cOR_CI;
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
%MEND OR_LOGISTIC;

/*********macro end**********************************************/
/*Outcome var name list as below*/
	*   "AllPTBvsFullTerm"
			"AllPTBvsAllTerm"
			"SpPTBvsHealthyFullTerm"
			"SpPTBvsHealthyTerm")   ;


/*-1-c18--------------------*/
/*create metabolites list*/
DATA VARLIST;
DO i = 1 TO 11900; *11900 in total for c18 column;
	MNAME = CAT('V', i);
  OUTPUT;
END;
RUN;
/*-1.1-visit 1st-----*/
DATA MG_C18_V1;
	SET ATLAA.MG_C18;
	IF VISIT=1;
RUN;

/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
/*-1.1.1--AllPTBvsFullTerm-----------------*/
%LET OUTCOME=AllPTBvsFullTerm;
DATA TMP;
	SET MG_C18_V1;
	TMPVAR=INPUT(&OUTCOME., 8.);
	IF &OUTCOME.="NA" THEN TMPVAR=.;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._c18_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._c18_v1))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsFullTerm;
PROC EXPORT DATA=ATLAA.Out_&outcome._c18_v1
    OUTFILE="&path.\MWAS_&OUTCOME._v1_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.1.2--AllPTBvsAllTerm-----------------*/
%LET OUTCOME=AllPTBvsAllTerm;
/*EXECUTE macro*/
DATA TMP;
	SET MG_C18_V1;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._c18_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._c18_v1))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsAllTerm;
PROC EXPORT DATA=ATLAA.Out_&outcome._c18_v1
    OUTFILE="&path.\MWAS_&OUTCOME._v1_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.1.3--SpPTBvsHealthyFullTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
DATA TMP;
	SET MG_C18_V1;
	TMPVAR=INPUT(&OUTCOME., 8.);
	IF &OUTCOME.="NA" THEN TMPVAR=.;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsFullTerm_c18_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsFullTerm_c18_v1))');
 RUN;
/*export*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsFullTerm_c18_v1
    OUTFILE="&path.\MWAS_&OUTCOME._v1_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.1.4--SpPTBvsHealthyTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyTerm;
DATA TMP;
	SET MG_C18_V1;
	TMPVAR=INPUT(&OUTCOME., 8.);
	IF &OUTCOME.="NA" THEN TMPVAR=.;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsTerm_c18_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsTerm_c18_v1))');
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */
/*export*/
%LET OUTCOME=SpPTBvsHealthyTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsTerm_c18_v1
    OUTFILE="&path.\MWAS_&OUTCOME._v1_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2-visit 2nd-----*/
DATA MG_C18_V2;
	SET ATLAA.MG_C18;
	IF VISIT=2;
RUN;


/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
/*-1.2.1--AllPTBvsFullTerm-----------------*/
%LET OUTCOME=AllPTBvsFullTerm;
DATA TMP;
	SET MG_C18_V2;
	TMPVAR=INPUT(&OUTCOME., 8.);
	IF &OUTCOME.="NA" THEN TMPVAR=.;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._c18_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._c18_v2))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsFullTerm;
PROC EXPORT DATA=ATLAA.Out_AllPTBvsFullTerm_c18_v2
    OUTFILE="&path.\MWAS_AllPTBvsFullTerm_v2_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2.2--AllPTBvsAllTerm-----------------*/
%LET OUTCOME=AllPTBvsAllTerm;
/*EXECUTE macro*/
DATA TMP;
	SET MG_C18_V2;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._c18_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._c18_v2))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsAllTerm;
PROC EXPORT DATA=ATLAA.Out_AllPTBvsAllTerm_c18_v2
    OUTFILE="&path.\MWAS_AllPTBvsAllTerm_v2_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2.3--SpPTBvsHealthyFullTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
DATA TMP;
	SET MG_C18_V2;
	TMPVAR=INPUT(&OUTCOME., 8.);
	IF &OUTCOME.="NA" THEN TMPVAR=.;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsFullTerm_c18_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsFullTerm_c18_v2))');
 RUN;
/*export*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsFullTerm_c18_v2
    OUTFILE="&path.\MWAS_SpPTBvsHealthyFullTerm_v2_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2.4--SpPTBvsHealthyTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyTerm;
DATA TMP;
	SET MG_C18_V2;
	TMPVAR=INPUT(&OUTCOME., 8.);
	IF &OUTCOME.="NA" THEN TMPVAR=.;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsTerm_c18_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsTerm_c18_v2))');
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */
/*export*/
%LET OUTCOME=SpPTBvsHealthyTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsTerm_c18_v2
    OUTFILE="&path.\MWAS_SpPTBvsHealthyTerm_v2_c18.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;


/*-2-hilic--------------------*/
/*create metabolites list*/
DATA VARLIST;
DO i = 1 TO 13614; *13614 in total for hilic column;
	MNAME = CAT('V', i);
  OUTPUT;
END;
RUN;

/*-2.1-visit 1st-----*/
DATA MG_hilic_V1;
	SET ATLAA.MG_hilic;
	IF VISIT=1;
RUN;
DATA TMP;
	SET MG_hilic_V1;
RUN;

/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
/*-1.1.1--AllPTBvsFullTerm-----------------*/
%LET OUTCOME=AllPTBvsFullTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._hilic_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._hilic_v1))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsFullTerm;
PROC EXPORT DATA=ATLAA.Out_&outcome._hilic_v1
    OUTFILE="&path.\MWAS_AllPTBvsFullTerm_v1_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.1.2--AllPTBvsAllTerm-----------------*/
%LET OUTCOME=AllPTBvsAllTerm;
/*EXECUTE macro*/
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._hilic_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._hilic_v1))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsAllTerm;
PROC EXPORT DATA=ATLAA.Out_&outcome._hilic_v1
    OUTFILE="&path.\MWAS_AllPTBvsAllTerm_v1_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.1.3--SpPTBvsHealthyFullTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsFullTerm_hilic_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsFullTerm_hilic_v1))');
 RUN;
/*export*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsFullTerm_hilic_v1
    OUTFILE="&path.\MWAS_SpPTBvsHealthyFullTerm_v1_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.1.4--SpPTBvsHealthyTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsTerm_hilic_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsTerm_hilic_v1))');
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */
/*export*/
%LET OUTCOME=SpPTBvsHealthyTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsTerm_hilic_v1
    OUTFILE="&path.\MWAS_SpPTBvsHealthyTerm_v1_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2-visit 2nd-----*/
DATA MG_hilic_V2;
	SET ATLAA.MG_hilic;
	IF VISIT=2;
RUN;
DATA TMP;
	SET MG_hilic_V2;
RUN;

/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
/*-1.2.1--AllPTBvsFullTerm-----------------*/
%LET OUTCOME=AllPTBvsFullTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._hilic_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._hilic_v2))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsFullTerm;
PROC EXPORT DATA=ATLAA.Out_&outcome._hilic_v2
    OUTFILE="&path.\MWAS_AllPTBvsFullTerm_v2_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2.2--AllPTBvsAllTerm-----------------*/
%LET OUTCOME=AllPTBvsAllTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._hilic_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_&outcome._hilic_v2))');
 RUN;
/*export*/
%LET OUTCOME=AllPTBvsAllTerm;
PROC EXPORT DATA=ATLAA.Out_&outcome._hilic_v2
    OUTFILE="&path.\MWAS_AllPTBvsAllTerm_v2_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2.3--SpPTBvsHealthyFullTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsFullTerm_hilic_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsFullTerm_hilic_v2))');
 RUN;
/*export*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsFullTerm_hilic_v2
    OUTFILE="&path.\MWAS_SpPTBvsHealthyFullTerm_v2_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;

/*-1.2.4--SpPTBvsHealthyTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyTerm;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsTerm_hilic_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,'||MNAME||',&outcome.,ATLAA.Out_SpPTBvsTerm_hilic_v2))');
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */
/*export*/
%LET OUTCOME=SpPTBvsHealthyTerm;
PROC EXPORT DATA=ATLAA.Out_SpPTBvsTerm_hilic_v2
    OUTFILE="&path.\MWAS_SpPTBvsHealthyTerm_v2_hilic.xlsx"
    DBMS=XLSX
    REPLACE;
RUN;



