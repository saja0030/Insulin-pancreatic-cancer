*============================================================
* Fasting status and age categories
*============================================================
tab fasta_prov casecontrol if caseset_order==1
* Exclude individuals with fasting time <4 hours from protein exposure analyses and plots
drop if fasta_prov==0

* Age at baseline: <55 years versus >=55 years
gen age_cat55 = age
recode age_cat55 (min/54.999=1)(55/max=2)
*============================================================
* Insulin: preparation
*============================================================
tab insulin casecontrol if out_of_range_insulin==1
* Replace out-of-range values with 2.95/sqrt(2)
replace insulin_est=2.95/sqrt(2) if out_of_range_insulin==1
sum insulin_est if casecontrol==0,d
* Log2 transformation and standardization
gen log_insulin=log(insulin_est)
replace log_insulin=log(insulin_est)/log(2)
sum log_insulin
gen logst_insulin=(log_insulin-2.553006)/0.9253606
*============================================================
* C-peptide: preparation
*============================================================
tab cp casecontrol if out_of_range_cp==1
* No values out of range
sum cp_est if casecontrol==0,d
* Log2 transformation and standardization
gen log_cp=log(cp_est)
replace log_cp=log(cp_est)/log(2)
sum log_cp
gen logst_cp=(log_cp-1.489086)/0.6529162
*============================================================
* Free IGF: preparation
*============================================================
tab free_igf casecontrol if out_of_range_free_igf==1
* Replace out-of-range values with 0.26/sqrt(2)
replace free_igf_est=0.26/sqrt(2) if out_of_range_free_igf==1
sum free_igf_est if casecontrol==0,d
* Log2 transformation and standardization
gen log_freeigf=log(free_igf_est)
replace log_freeigf=log(free_igf_est)/log(2)
sum log_freeigf
gen logst_freeigf=(log_freeigf-(-0.1629234))/1.767045
*============================================================
* Total IGF: preparation
*============================================================
tab total_igf casecontrol if out_of_range_total_igf==1
* No values out of range
sum total_igf_est if casecontrol==0,d
* Log2 transformation and standardization
gen log_totaligf=log(total_igf_est)
replace log_totaligf=log(total_igf_est)/log(2)
sum log_totaligf
gen logst_totaligf=(log_totaligf-7.69572)/0.6044483
*============================================================
* IGF-binding protein: preparation
*============================================================
tab igfbp casecontrol if out_of_range_igfbp==1
* Replace out-of-range values with 1/sqrt(2)
replace igfbp_est=1/sqrt(2) if out_of_range_igfbp==1
sum igfbp_est if casecontrol==0,d
* Log2 transformation and standardization
gen log_igfbp=log(igfbp_est)
replace log_igfbp=log(igfbp_est)/log(2)
sum log_igfbp
gen logst_igfbp=(log_igfbp-1.884016)/1.213761
*============================================================
* Missing-data handling for adjusted models
*============================================================
misstable sum insulin_est cp_est free_igf_est total_igf_est igfbp_est bmi sm_status utbild2 diabetes_yesno
* Assign a missing-data category to covariates (not primary exposures)
recode sm_status (.=9)
recode utbild2 (.=9)
recode diabetes_yesno (.=9)
recode diabetes_notyp1 (.=9)
* Mean imputation of BMI
summarize bmi
gen bmi_imp=bmi
replace bmi_imp = r(mean) if missing(bmi)
gen bmi_imp_cat=bmi_imp
recode bmi_imp_cat (min/24.999=1)(25/29.999=2)(30/max=3)
*============================================================
* Insulin: adjusted subgroup analyses, first blood draw
*============================================================
* Overall model: adjusted for BMI, smoking, education and diabetes
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
* BMI categories: normal weight, overweight, obese
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1,group(caseset)or
estimates store model1
clogit casecontrol i.bmi_imp_cat#c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==2
tab casecontrol if caseset_order==1 & bmi_imp_cat==3
tab casecontrol if caseset_order==1 & sm_status==9
tab casecontrol if caseset_order==1 & utbild2==9
tab casecontrol if caseset_order==1 & diabetes_yesno==9
restore
* Diabetes
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol ib0.diabetes_yesno#c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & diabetes_yesno==1
tab casecontrol if caseset_order==1 & diabetes_yesno==0
tab casecontrol if caseset_order==1 & sm_status==9
tab casecontrol if caseset_order==1 & utbild2==9
tab casecontrol if caseset_order==1 & diabetes_yesno==9
restore
* Education
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.utbild2#c.logst_insulin c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & utbild2==1
tab casecontrol if caseset_order==1 & utbild2==2
tab casecontrol if caseset_order==1 & utbild2==3
tab casecontrol if caseset_order==1 & sm_status==9
tab casecontrol if caseset_order==1 & utbild2==9
tab casecontrol if caseset_order==1 & diabetes_yesno==9
restore
* Time between sampling and diagnosis
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.lagtime_grp2#c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & lagtime_grp2==1
tab casecontrol if caseset_order==1 & lagtime_grp==2
tab casecontrol if caseset_order==1 & lagtime_grp==3
tab casecontrol if caseset_order==1 & lagtime_grp2==4
tab casecontrol if caseset_order==1 & sm_status==9
tab casecontrol if caseset_order==1 & utbild2==9
tab casecontrol if caseset_order==1 & diabetes_yesno==9
restore
* Smoking
clogit casecontrol c.logst_insulin c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.sm_status#c.logst_insulin c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & sm_status==1
tab casecontrol if caseset_order==1 & sm_status==2
tab casecontrol if caseset_order==1 & sm_status==3
tab casecontrol if caseset_order==1 & sm_status==9
tab casecontrol if caseset_order==1 & utbild2==9
tab casecontrol if caseset_order==1 & diabetes_yesno==9
restore
* Age at baseline (<55 versus >=55 years)
clogit casecontrol c.logst_insulin i.age_cat55 ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.age_cat55#c.logst_insulin ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & age_cat55==1
tab casecontrol if caseset_order==1 & age_cat55==2
tab casecontrol if caseset_order==1 & sm_status==9
tab casecontrol if caseset_order==1 & utbild2==9
tab casecontrol if caseset_order==1 & diabetes_yesno==9
restore
*============================================================
* C-peptide: adjusted subgroup analyses, first blood draw
*============================================================
* Overall model: adjusted for BMI, smoking, education and diabetes
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
* BMI categories: normal weight, overweight, obese
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1,group(caseset)or
estimates store model1
clogit casecontrol i.bmi_imp_cat#c.logst_cp c.bmi_imp_cat ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==2
tab casecontrol if caseset_order==1 & bmi_imp_cat==3
restore
* Diabetes
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=., group(caseset)or
estimates store model1
clogit casecontrol i.diabetes_yesno#c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=., group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & diabetes_yesno==0
tab casecontrol if caseset_order==1 & diabetes_yesno==1
restore
* Education
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.utbild2#c.logst_cp c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & utbild2==1
tab casecontrol if caseset_order==1 & utbild2==2
tab casecontrol if caseset_order==1 & utbild2==3
restore
* Time between sampling and diagnosis
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.lagtime_grp2#c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & lagtime_grp2==1
tab casecontrol if caseset_order==1 & lagtime_grp==2
tab casecontrol if caseset_order==1 & lagtime_grp==3
tab casecontrol if caseset_order==1 & lagtime_grp2==4
restore
* Smoking
clogit casecontrol c.logst_cp c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.sm_status#c.logst_cp c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & sm_status==1
tab casecontrol if caseset_order==1 & sm_status==2
tab casecontrol if caseset_order==1 & sm_status==3
restore
* Age at baseline (<55 versus >=55 years)
clogit casecontrol c.logst_cp i.age_cat55 ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.age_cat55#c.logst_cp ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & age_cat55==1
tab casecontrol if caseset_order==1 & age_cat55==2
restore
*============================================================
* Free IGF: adjusted subgroup analyses, first blood draw
*============================================================
* Overall model: adjusted for BMI, smoking, education and diabetes
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
* BMI categories: normal weight, overweight, obese
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 & bmi_cat2!=.,group(caseset)or
estimates store model1
clogit casecontrol i.bmi_cat2#c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & bmi_cat2==1
tab casecontrol if caseset_order==1 & bmi_cat2==2
tab casecontrol if caseset_order==1 & bmi_cat2==3
restore
* Diabetes
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.diabetes_yesno#c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & diabetes_yesno==0
tab casecontrol if caseset_order==1 & diabetes_yesno==1
restore
* Education
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.utbild2#c.logst_freeigf c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & utbild2==1
tab casecontrol if caseset_order==1 & utbild2==2
tab casecontrol if caseset_order==1 & utbild2==3
restore
* Time between sampling and diagnosis
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.lagtime_grp2#c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & lagtime_grp2==1
tab casecontrol if caseset_order==1 & lagtime_grp==2
tab casecontrol if caseset_order==1 & lagtime_grp==3
tab casecontrol if caseset_order==1 & lagtime_grp2==4
restore
* Smoking
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.sm_status#c.logst_freeigf c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & sm_status==1
tab casecontrol if caseset_order==1 & sm_status==2
tab casecontrol if caseset_order==1 & sm_status==3
restore
* Age at baseline (<55 versus >=55 years)
clogit casecontrol c.logst_freeigf i.age_cat55 ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.age_cat55#c.logst_freeigf ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & age_cat55==1
tab casecontrol if caseset_order==1 & age_cat55==2
restore
*============================================================
* Total IGF: adjusted subgroup analyses, first blood draw
*============================================================
* Overall model: adjusted for BMI, smoking, education and diabetes
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
* BMI categories: normal weight, overweight, obese
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 & bmi_imp_cat!=.,group(caseset)or
estimates store model1
clogit casecontrol i.bmi_imp_cat#c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==2
tab casecontrol if caseset_order==1 & bmi_imp_cat==3
restore
* Diabetes
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.diabetes_yesno#c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & diabetes_yesno==0
tab casecontrol if caseset_order==1 & diabetes_yesno==1
restore
* Education
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.utbild2#c.logst_totaligf c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & utbild2==1
tab casecontrol if caseset_order==1 & utbild2==2
tab casecontrol if caseset_order==1 & utbild2==3
restore
* Time between sampling and diagnosis
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.lagtime_grp2#c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & lagtime_grp2==1
tab casecontrol if caseset_order==1 & lagtime_grp==2
tab casecontrol if caseset_order==1 & lagtime_grp==3
tab casecontrol if caseset_order==1 & lagtime_grp2==4
restore
* Smoking
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.sm_status#c.logst_totaligf c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & sm_status==1
tab casecontrol if caseset_order==1 & sm_status==2
tab casecontrol if caseset_order==1 & sm_status==3
restore
* Age at baseline (<55 versus >=55 years)
clogit casecontrol c.logst_totaligf i.age_cat55 ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.age_cat55#c.logst_totaligf ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & age_cat55==1
tab casecontrol if caseset_order==1 & age_cat55==2
restore
*============================================================
* IGF-binding protein: adjusted subgroup analyses, first blood draw
*============================================================
* Overall model: adjusted for BMI, smoking, education and diabetes
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
* BMI categories: normal weight, overweight, obese
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1,group(caseset)or
estimates store model1
clogit casecontrol i.bmi_imp_cat#c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==1
tab casecontrol if caseset_order==1 & bmi_imp_cat==2
tab casecontrol if caseset_order==1 & bmi_imp_cat==3
restore
* Diabetes
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.diabetes_yesno#c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & diabetes_yesno==0
tab casecontrol if caseset_order==1 & diabetes_yesno==1
restore
* Education
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1 & utbild2!=., group(caseset)or
estimates store model1
clogit casecontrol i.utbild2#c.logst_igfbp c.bmi_imp ib3.sm_status ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & utbild2==1
tab casecontrol if caseset_order==1 & utbild2==2
tab casecontrol if caseset_order==1 & utbild2==3
restore
* Time between sampling and diagnosis
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.lagtime_grp2#c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & lagtime_grp2==1
tab casecontrol if caseset_order==1 & lagtime_grp==2
tab casecontrol if caseset_order==1 & lagtime_grp==3
tab casecontrol if caseset_order==1 & lagtime_grp2==4
restore
* Smoking
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 & sm_status!=., group(caseset)or
estimates store model1
clogit casecontrol i.sm_status#c.logst_igfbp c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 & sm_status!=., group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & sm_status==1
tab casecontrol if caseset_order==1 & sm_status==2
tab casecontrol if caseset_order==1 & sm_status==3
restore
* Age at baseline (<55 versus >=55 years)
clogit casecontrol c.logst_igfbp i.age_cat55 ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
estimates store model1
clogit casecontrol i.age_cat55#c.logst_igfbp ib3.sm_status c.bmi_imp ib3.utbild2 ib0.diabetes_yesno if caseset_order==1 , group(caseset)or
estimates store model2
lrtest model2 model1
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & age_cat55==1
tab casecontrol if caseset_order==1 & age_cat55==2
restore
