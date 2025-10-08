%let path=C:\Users\MREN30\OneDrive - Emory\1_Ongoing_project\OMIT PTB R01\Mengyuan\1_Aim2_TRAP_metabolome_PTB\3_Outputs\1_Internal_validation\SAS_part\2017y;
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
%MACRO OR_LOGISTIC(DF, VISIT, META, OUTCOME, OUTDF);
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

/*-VISIT-1-------------------------------------*/
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
/*-1.1.1--AllPTBvsFullTerm-----------------*/
%LET OUTCOME=AllPTBvsFullTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v1" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav1;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Preterm" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="FullTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP, 1,'||MEDIATOR||',&outcome.,ATLAA.Out_&outcome._v1))');
 RUN;

/*-1.1.2--AllPTBvsAllTerm-----------------*/
%LET OUTCOME=AllPTBvsAllTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v1" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav1;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Preterm" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="AllTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP, 1,'||MEDIATOR||',&outcome.,ATLAA.Out_&outcome._v1))');
 RUN;

/*-1.1.3--SpPTBvsHealthyFullTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v1" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav1;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Spontaneous Preterm" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="Healthy FullTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN; 
DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsFullTerm_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP, 1, '||MEDIATOR||',&outcome.,ATLAA.Out_SpPTBvsFullTerm_v1))');
 RUN;

/*-1.1.4--SpPTBvsHealthyTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v1" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav1;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Spontaneous Preterm" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="Healthy AllTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN; 
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsHealthyTerm_v1))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP, 1, '||MEDIATOR||',&outcome.,ATLAA.Out_SpPTBvsHealthyTerm_v1))');
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */

/*-1.1.5--MERGE VISIT 1-----------------*/
/*Outcome var name list as below*/
	*   "AllPTBvsFullTerm"
			"AllPTBvsAllTerm"
			"SpPTBvsHealthyFullTerm"
			"SpPTBvsHealthyTerm")   ;
DATA TMP1;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_allptbvsallterm_v1;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v1";
	OUTCOME = "AllPTBvsAllTerm";
RUN;
DATA TMP2;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_allptbvsfullterm_v1;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v1";
	OUTCOME = "AllPTBvsFullTerm";
RUN;
DATA TMP3;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_spptbvshealthyterm_v1;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v1";
	OUTCOME = "SpPTBvsHealthyTerm";
RUN;
DATA TMP4;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_spptbvsfullterm_v1;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v1";
	OUTCOME = "SpPTBvsHealthyFullTerm";
RUN;
DATA ATLAA.PTBS_v1;
	SET TMP4 TMP1 TMP2 TMP3;
RUN;


/*-VISIT-2-------------------------------------*/
/*EXECUTE macro*/
OPTIONS NOSOURCE NONOTES NOMPRINT NOMLOGIC NOSYMBOLGEN; /* Suppress log details */
ODS RESULTS OFF; /* Disable Results Viewer output */
ODS LISTING CLOSE; /* Disable listing output */
/*-1.1.1--AllPTBvsFullTerm-----------------*/
%LET OUTCOME=AllPTBvsFullTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v2" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav2;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Preterm" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="FullTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,2,'||MEDIATOR||',&outcome.,ATLAA.Out_&outcome._v2))');
 RUN;

/*-1.1.2--AllPTBvsAllTerm-----------------*/
%LET OUTCOME=AllPTBvsAllTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v2" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav2;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Preterm" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="AllTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN;
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_&outcome._v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,2,'||MEDIATOR||',&outcome.,ATLAA.Out_&outcome._v2))');
 RUN;

/*-1.1.3--SpPTBvsHealthyFullTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyFullTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v2" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav2;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Spontaneous Pret" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="Healthy FullTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN; 
DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsFullTerm_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,2,'||MEDIATOR||',&outcome.,ATLAA.Out_SpPTBvsFullTerm_v2))');
 RUN;

/*-1.1.4--SpPTBvsHealthyTerm-----------------*/
%LET OUTCOME=SpPTBvsHealthyTerm;
/*create metabolites list*/
DATA VARLIST;
	SET ATLAA.DICT;
	IF VISIT = "v2" & OUTCOME = "&OUTCOME.";
RUN;
/*create dataset*/
DATA TMP;
	SET atlaa.datav2;
	IF &OUTCOME.="" THEN TMPVAR=.;
	ELSE IF &OUTCOME.="Spontaneous Pre" THEN TMPVAR=1;
	ELSE IF &OUTCOME.="Healthy AllTerm" THEN TMPVAR=0;
	DROP &OUTCOME.;
	RENAME TMPVAR=&OUTCOME.;
RUN; 
 DATA _NULL_; 
   SET VARLIST; 
   IF _N_=1 THEN CALL EXECUTE('%NRSTR(%BLK_DF(ATLAA.Out_SpPTBvsHealthyTerm_v2))'); 
   CALL EXECUTE('%NRSTR(%OR_LOGISTIC(TMP,2,'||MEDIATOR||',&outcome.,ATLAA.Out_SpPTBvsHealthyTerm_v2))');
 RUN;
OPTIONS SOURCE NOTES; /* Restore default log settings */
ODS LISTING; /* Re-enable listing output */
ODS RESULTS ON; /* Re-enable Results Viewer output */

/*-1.1.5--MERGE VISIT 1-----------------*/
/*Outcome var name list as below*/
	*   "AllPTBvsFullTerm"
			"AllPTBvsAllTerm"
			"SpPTBvsHealthyFullTerm"
			"SpPTBvsHealthyTerm")   ;
DATA TMP1;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_allptbvsallterm_v2;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v2";
	OUTCOME = "AllPTBvsAllTerm";
RUN;
DATA TMP2;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_allptbvsfullterm_v2;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v2";
	OUTCOME = "AllPTBvsFullTerm";
RUN;
DATA TMP3;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_spptbvshealthyterm_v2;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v2";
	OUTCOME = "SpPTBvsHealthyTerm";
RUN;
DATA TMP4;
	RETAIN OUTCOME VISIT COMPONENTS;
	SET ATLAA.Out_spptbvsfullterm_v2;
	IF _N_ = 1 THEN DELETE;
	VISIT = "v2";
	OUTCOME = "SpPTBvsHealthyFullTerm";
RUN;
DATA ATLAA.PTBS_v2;
	SET TMP4 TMP1 TMP2 TMP3;
RUN;

/*---EXPORT------*/
DATA ATLAA.PTBS_final;
	SET ATLAA.PTBS_v1 ATLAA.PTBS_v2;
RUN;
/*export*/
PROC EXPORT DATA=ATLAA.PTBS_final
    OUTFILE="&path.\1_MWAS_PTB_subtypes_2017y.csv"
    DBMS=csv
    REPLACE;
RUN;





