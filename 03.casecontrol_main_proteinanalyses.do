*==============================================================
* Fasting status and missing-data handling
*==============================================================
tab fasta_prov casecontrol if caseset_order==1
* Exclude samples with fasting time <4 hours from protein exposure analyses and plots
drop if fasta_prov==0

* Explore missing data for adjusted models
misstable sum insulin_est cp_est free_igf_est total_igf_est igfbp_est bmi sm_status utbild2 diabetes_yesno
* Assign a missing-data category to covariates (not primary exposures)
recode sm_status (.=9)
recode utbild2 (.=9)
recode diabetes_yesno (.=9)
* Mean imputation for BMI
summarize bmi
gen bmi_imp=bmi
replace bmi_imp = r(mean) if missing(bmi)
*==============================================================
* Insulin
*==============================================================
* Out-of-range values set to 2.95/sqrt(2)
tab insulin casecontrol if out_of_range_insulin==1
replace insulin_est=2.95/sqrt(2) if out_of_range_insulin==1
sum insulin_est if casecontrol==0,d
* Tertiles based on controls from the same cohort
pctile pct = insulin_est if casecontrol==0 & caseset_order==1, nq(3)
list pct in 1/3
gen insulin_tert = insulin_est
recode insulin_tert (min/4.29=1)(4.29/6.59=2)(6.59/max=3)
tab insulin_tert casecontrol if caseset_order==1,col
tab insulin_tert casecontrol if caseset_order==1,chi2
* Quartiles based on controls only
_pctile insulin_est if casecontrol==0 & caseset_order==1, nq(4)
local q1 = r(r1)
local q2 = r(r2)
local q3 = r(r3)
gen insulin_quart = .
replace insulin_quart = 1 if insulin_est <= `q1'
replace insulin_quart = 2 if insulin_est > `q1' & insulin_est <= `q2'
replace insulin_quart = 3 if insulin_est > `q2' & insulin_est <= `q3'
replace insulin_quart = 4 if insulin_est > `q3'
tab insulin_quart casecontrol if caseset_order==1, missing
sum insulin_est if insulin_quart==1 & caseset_order==1 & casecontrol==1, d
sum insulin_est if insulin_quart==1 & caseset_order==1 & casecontrol==0, d
sum insulin_est if insulin_quart==2 & caseset_order==1 & casecontrol==1, d
sum insulin_est if insulin_quart==2 & caseset_order==1 & casecontrol==0, d
sum insulin_est if insulin_quart==3 & caseset_order==1 & casecontrol==1, d
sum insulin_est if insulin_quart==3 & caseset_order==1 & casecontrol==0, d
sum insulin_est if insulin_quart==4 & caseset_order==1 & casecontrol==1, d
sum insulin_est if insulin_quart==4 & caseset_order==1 & casecontrol==0, d
* Group comparisons
ttest insulin_est if caseset_order==1, by(casecontrol) /*First sample*/
ttest insulin_est if caseset_order2==1, by(casecontrol) /*Last sample*/
drop if fasta_prov==0
sum insulin_est if casecontrol==1 & caseset_order==1, d
sum insulin_est if casecontrol==0 & caseset_order==1, d
ttest insulin_est if diabetes_yesno==0, by(casecontrol)
ttest insulin_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest insulin_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest insulin_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest insulin_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest insulin_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)
* Log2 transformation and standardization
gen log_insulin=log(insulin_est)
replace log_insulin=log(insulin_est)/log(2)
sum log_insulin
gen logst_insulin=(log_insulin-2.553006)/0.9253606
sum logst_insulin
* Associations with alcohol consumption and BMI
regress insulin_est alkosum1 age_cat gender if casecontrol==0
drop if fasta_prov==0
gen bmi5 = (bmi/5)
* First blood draw, BMI per 5 units, controls only
regress logst_insulin bmi5 age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, controls only
regress logst_insulin bmi age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, cases and controls
regress logst_insulin bmi age gender if caseset_order==1
* Conditional logistic regression: unadjusted, first blood draw
clogit casecontrol c.logst_insulin if caseset_order==1, group(caseset)or
clogit casecontrol i.insulin_tert if caseset_order==1, group(caseset) or
clogit casecontrol i.insulin_quart if caseset_order==1, group(caseset) or
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1 & insulin_quart==1
tab casecontrol if caseset_order==1 & insulin_quart==2
tab casecontrol if caseset_order==1 & insulin_quart==3
tab casecontrol if caseset_order==1 & insulin_quart==4
restore
* Adjusted models: first blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
clogit casecontrol i.insulin_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
clogit casecontrol i.insulin_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & insulin_tert==1
tab casecontrol if caseset_order==1 & insulin_tert==2
tab casecontrol if caseset_order==1 & insulin_tert==3
tab casecontrol if caseset_order==1 & insulin_quart==1
tab casecontrol if caseset_order==1 & insulin_quart==2
tab casecontrol if caseset_order==1 & insulin_quart==3
tab casecontrol if caseset_order==1 & insulin_quart==4
restore
* Adjusted models: last blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset)or
clogit casecontrol i.insulin_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
clogit casecontrol i.insulin_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order2==1
tab casecontrol if caseset_order2==1 & insulin_tert==1
tab casecontrol if caseset_order2==1 & insulin_tert==2
tab casecontrol if caseset_order2==1 & insulin_tert==3
tab casecontrol if caseset_order2==1 & insulin_quart==1
tab casecontrol if caseset_order2==1 & insulin_quart==2
tab casecontrol if caseset_order2==1 & insulin_quart==3
tab casecontrol if caseset_order2==1 & insulin_quart==4
restore
* Adjusted models: excluding diabetes (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_insulin c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset)or
clogit casecontrol i.insulin_tert c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
clogit casecontrol i.insulin_quart c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
* Number of observations
preserve
drop if diabetes_yesno==1
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & insulin_tert==1
tab casecontrol if caseset_order==1 & insulin_tert==2
tab casecontrol if caseset_order==1 & insulin_tert==3
tab casecontrol if caseset_order==1 & insulin_quart==1
tab casecontrol if caseset_order==1 & insulin_quart==2
tab casecontrol if caseset_order==1 & insulin_quart==3
tab casecontrol if caseset_order==1 & insulin_quart==4
restore
*==============================================================
* C-peptide
*==============================================================
* No values out of range
tab cp casecontrol if out_of_range_cp==1
sum cp_est if casecontrol==0,d
* Tertiles based on controls from the same cohort
pctile pct2 = cp_est if casecontrol==0 & caseset_order==1, nq(3)
list pct2 in 1/3
gen cp_tert = cp_est
recode cp_tert (min/2.217=1)(2.217/3.064=2)(3.064/max=3)
tab cp_tert casecontrol if order==1,col
tab cp_tert casecontrol if order==1,chi2
* Quartiles based on controls only
_pctile cp_est if casecontrol==0 & caseset_order==1, nq(4)
local q1 = r(r1)
local q2 = r(r2)
local q3 = r(r3)
gen cp_quart = .
replace cp_quart = 1 if cp_est <= `q1'
replace cp_quart = 2 if cp_est > `q1' & cp_est <= `q2'
replace cp_quart = 3 if cp_est > `q2' & cp_est <= `q3'
replace cp_quart = 4 if cp_est > `q3'
tab cp_quart casecontrol if caseset_order==1, missing
sum cp_est if cp_quart==1 & caseset_order==1 & casecontrol==1, d
sum cp_est if cp_quart==1 & caseset_order==1 & casecontrol==0, d
sum cp_est if cp_quart==2 & caseset_order==1 & casecontrol==1, d
sum cp_est if cp_quart==2 & caseset_order==1 & casecontrol==0, d
sum cp_est if cp_quart==3 & caseset_order==1 & casecontrol==1, d
sum cp_est if cp_quart==3 & caseset_order==1 & casecontrol==0, d
sum cp_est if cp_quart==4 & caseset_order==1 & casecontrol==1, d
sum cp_est if cp_quart==4 & caseset_order==1 & casecontrol==0, d
* Group comparisons
ttest cp_est, by(casecontrol)
ttest cp_est if caseset_order==1, by(casecontrol) /*First sample*/
ttest cp_est if caseset_order2==1, by(casecontrol) /*Last sample*/
sum cp_est if casecontrol==1 & caseset_order==1,d
sum cp_est if casecontrol==0 & caseset_order==1,d
drop if fasta_prov==0
ttest cp_est if diabetes_yesno==0, by(casecontrol)
ttest cp_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest cp_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest cp_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest cp_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest cp_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)
* Log2 transformation and standardization
gen log_cp=log(cp_est)
replace log_cp=log(cp_est)/log(2)
sum log_cp
gen logst_cp=(log_cp-1.489086)/0.6529162
sum logst_cp, d
* Associations with alcohol consumption and BMI
regress cp_est alkosum1 age_cat gender if casecontrol==0
drop if fasta_prov==0
* First blood draw, BMI per 5 units, controls only
regress logst_cp bmi5 age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, controls only
regress logst_cp bmi age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, cases and controls
regress logst_cp bmi age gender if caseset_order==1
* Conditional logistic regression: unadjusted, first blood draw
clogit casecontrol c.logst_cp if caseset_order==1, group(caseset)or
clogit casecontrol i.cp_tert if caseset_order==1, group(caseset) or
clogit casecontrol i.cp_quart if caseset_order==1, group(caseset) or
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1 & cp_quart==1
tab casecontrol if caseset_order==1 & cp_quart==2
tab casecontrol if caseset_order==1 & cp_quart==3
tab casecontrol if caseset_order==1 & cp_quart==4
restore
* Adjusted models: first blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
clogit casecontrol i.cp_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
clogit casecontrol i.cp_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & cp_tert==1
tab casecontrol if caseset_order==1 & cp_tert==2
tab casecontrol if caseset_order==1 & cp_tert==3
tab casecontrol if caseset_order==1 & cp_quart==1
tab casecontrol if caseset_order==1 & cp_quart==2
tab casecontrol if caseset_order==1 & cp_quart==3
tab casecontrol if caseset_order==1 & cp_quart==4
restore
* Adjusted models: last blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset)or
clogit casecontrol i.cp_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
clogit casecontrol i.cp_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
* Number of observations
preserve
drop if diabetes_yesno==.
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order2==1
tab casecontrol if caseset_order2==1 & cp_tert==1
tab casecontrol if caseset_order2==1 & cp_tert==2
tab casecontrol if caseset_order2==1 & cp_tert==3
tab casecontrol if caseset_order2==1 & cp_quart==1
tab casecontrol if caseset_order2==1 & cp_quart==2
tab casecontrol if caseset_order2==1 & cp_quart==3
tab casecontrol if caseset_order2==1 & cp_quart==4
restore
* Adjusted models: excluding diabetes (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_cp c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset)or
clogit casecontrol i.cp_tert c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
clogit casecontrol i.cp_quart c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
* Number of observations
preserve
drop if diabetes_yesno==1
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & cp_tert==1
tab casecontrol if caseset_order==1 & cp_tert==2
tab casecontrol if caseset_order==1 & cp_tert==3
tab casecontrol if caseset_order==1 & cp_quart==1
tab casecontrol if caseset_order==1 & cp_quart==2
tab casecontrol if caseset_order==1 & cp_quart==3
tab casecontrol if caseset_order==1 & cp_quart==4
restore
*==============================================================
* Free IGF
*==============================================================
* Out-of-range values set to 0.26/sqrt(2)
tab free_igf casecontrol if out_of_range_freeigf==1
replace free_igf_est=0.26/sqrt(2) if out_of_range_freeigf==1
sum free_igf_est if casecontrol==0,d
* Tertiles based on controls from the same cohort
pctile pct3 = free_igf_est if casecontrol==0 & caseset_order==1, nq(3)
list pct3 in 1/3
gen freeigf_tert = free_igf_est
recode freeigf_tert (min/0.496=1)(0.496/1.212=2)(1.212/max=3)
* Quartiles based on controls only
_pctile free_igf_est if casecontrol==0 & caseset_order==1, nq(4)
local q1 = r(r1)
local q2 = r(r2)
local q3 = r(r3)
gen freeigf_quart = .
replace freeigf_quart = 1 if free_igf_est <= `q1'
replace freeigf_quart = 2 if free_igf_est > `q1' & free_igf_est <= `q2'
replace freeigf_quart = 3 if free_igf_est > `q2' & free_igf_est <= `q3'
replace freeigf_quart = 4 if free_igf_est > `q3'
tab freeigf_quart casecontrol if caseset_order==1, missing
sum free_igf_est if freeigf_quart==1 & caseset_order==1 & casecontrol==1, d
sum free_igf_est if freeigf_quart==1 & caseset_order==1 & casecontrol==0, d
sum free_igf_est if freeigf_quart==2 & caseset_order==1 & casecontrol==1, d
sum free_igf_est if freeigf_quart==2 & caseset_order==1 & casecontrol==0, d
sum free_igf_est if freeigf_quart==3 & caseset_order==1 & casecontrol==1, d
sum free_igf_est if freeigf_quart==3 & caseset_order==1 & casecontrol==0, d
sum free_igf_est if freeigf_quart==4 & caseset_order==1 & casecontrol==1, d
sum free_igf_est if freeigf_quart==4 & caseset_order==1 & casecontrol==0, d
* Group comparisons
ttest free_igf_est, by(casecontrol)
ttest free_igf_est if caseset_order==1, by(casecontrol) /*First sample*/
ttest free_igf_est if caseset_order2==1, by(casecontrol) /*Last sample*/
drop if fasta_prov==0
ttest free_igf_est if diabetes_yesno==0, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)
sum free_igf_est if casecontrol==1 & caseset_order==1,d
sum free_igf_est if casecontrol==0 & caseset_order==1,d
* Log2 transformation and standardization
gen log_freeigf=log(free_igf_est)
replace log_freeigf=log(free_igf_est)/log(2)
sum log_freeigf
gen logst_freeigf=(log_freeigf-(-0.1629234))/1.767045
sum logst_freeigf, d
* Associations with alcohol consumption and BMI
regress free_igf_est alkosum1 age_cat gender if casecontrol==0
drop if fasta_prov==0
* First blood draw, BMI per 5 units, controls only
regress logst_freeigf bmi5 age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, controls only
regress logst_freeigf bmi age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, cases and controls
regress logst_freeigf bmi age gender if caseset_order==1
* Conditional logistic regression: unadjusted, first blood draw
clogit casecontrol c.logst_freeigf if caseset_order==1, group(caseset)or
clogit casecontrol i.freeigf_tert if caseset_order==1, group(caseset) or
clogit casecontrol i.freeigf_quart if caseset_order==1, group(caseset) or
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1 & freeigf_quart==1
tab casecontrol if caseset_order==1 & freeigf_quart==2
tab casecontrol if caseset_order==1 & freeigf_quart==3
tab casecontrol if caseset_order==1 & freeigf_quart==4
restore
* Adjusted models: first blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
clogit casecontrol i.freeigf_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
clogit casecontrol i.freeigf_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & freeigf_tert==1
tab casecontrol if caseset_order==1 & freeigf_tert==2
tab casecontrol if caseset_order==1 & freeigf_tert==3
tab casecontrol if caseset_order==1 & freeigf_quart==1
tab casecontrol if caseset_order==1 & freeigf_quart==2
tab casecontrol if caseset_order==1 & freeigf_quart==3
tab casecontrol if caseset_order==1 & freeigf_quart==4
restore
* Adjusted models: last blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset)or
clogit casecontrol i.freeigf_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
clogit casecontrol i.freeigf_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order2==1
tab casecontrol if caseset_order2==1 & freeigf_tert==1
tab casecontrol if caseset_order2==1 & freeigf_tert==2
tab casecontrol if caseset_order2==1 & freeigf_tert==3
tab casecontrol if caseset_order2==1 & freeigf_quart==1
tab casecontrol if caseset_order2==1 & freeigf_quart==2
tab casecontrol if caseset_order2==1 & freeigf_quart==3
tab casecontrol if caseset_order2==1 & freeigf_quart==4
restore
* Adjusted models: excluding diabetes (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_freeigf c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset)or
clogit casecontrol i.freeigf_tert c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
clogit casecontrol i.freeigf_quart c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
* Number of observations
preserve
drop if diabetes_yesno==1
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & freeigf_tert==1
tab casecontrol if caseset_order==1 & freeigf_tert==2
tab casecontrol if caseset_order==1 & freeigf_tert==3
tab casecontrol if caseset_order==1 & freeigf_quart==1
tab casecontrol if caseset_order==1 & freeigf_quart==2
tab casecontrol if caseset_order==1 & freeigf_quart==3
tab casecontrol if caseset_order==1 & freeigf_quart==4
restore
*==============================================================
* Total IGF
*==============================================================
* No values out of range
tab total_igf casecontrol if out_of_range_totaligf==1
sum total_igf_est if casecontrol==0,d
* Tertiles based on controls from the same cohort
pctile pct4 = total_igf_est if casecontrol==0 & caseset_order==1, nq(3)
list pct4 in 1/3
gen totaligf_tert = total_igf_est
recode totaligf_tert (min/183.439=1)(183.439/250.261=2)(250.261/max=3)
tab totaligf_tert casecontrol if order==1,col
tab totaligf_tert casecontrol if order==1,chi2
* Quartiles based on controls only
_pctile total_igf_est if casecontrol==0 & caseset_order==1, nq(4)
local q1 = r(r1)
local q2 = r(r2)
local q3 = r(r3)
gen totaligf_quart = .
replace totaligf_quart = 1 if total_igf_est <= `q1'
replace totaligf_quart = 2 if total_igf_est > `q1' & total_igf_est <= `q2'
replace totaligf_quart = 3 if total_igf_est > `q2' & total_igf_est <= `q3'
replace totaligf_quart = 4 if total_igf_est > `q3'
tab totaligf_quart casecontrol if caseset_order==1, missing
sum total_igf_est if totaligf_quart==1 & caseset_order==1 & casecontrol==1, d
sum total_igf_est if totaligf_quart==1 & caseset_order==1 & casecontrol==0, d
sum total_igf_est if totaligf_quart==2 & caseset_order==1 & casecontrol==1, d
sum total_igf_est if totaligf_quart==2 & caseset_order==1 & casecontrol==0, d
sum total_igf_est if totaligf_quart==3 & caseset_order==1 & casecontrol==1, d
sum total_igf_est if totaligf_quart==3 & caseset_order==1 & casecontrol==0, d
sum total_igf_est if totaligf_quart==4 & caseset_order==1 & casecontrol==1, d
sum total_igf_est if totaligf_quart==4 & caseset_order==1 & casecontrol==0, d
* Group comparisons
ttest total_igf_est, by(casecontrol)
ttest total_igf_est if caseset_order==1, by(casecontrol) /*First sample*/
ttest total_igf_est if caseset_order2==1, by(casecontrol) /*Last sample*/
drop if fasta_prov==0
ttest total_igf_est if diabetes_yesno==0, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)
sum total_igf_est if casecontrol==1 & caseset_order==1,d
sum total_igf_est if casecontrol==0 & caseset_order==1,d
* Log2 transformation and standardization
gen log_totaligf=log(total_igf_est)
replace log_totaligf=log(total_igf_est)/log(2)
sum log_totaligf
gen logst_totaligf=(log_totaligf-7.69572)/0.6044483
sum logst_totaligf, d
* Associations with alcohol consumption and BMI
regress total_igf_est alkosum1 age_cat gender if casecontrol==0
drop if fasta_prov==0
* First blood draw, BMI per 5 units, controls only
regress logst_totaligf bmi5 age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, controls only
regress logst_totaligf bmi age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, cases and controls
regress logst_totaligf bmi age gender if caseset_order==1
* Conditional logistic regression: unadjusted, first blood draw
clogit casecontrol c.logst_totaligf if caseset_order==1, group(caseset)or
clogit casecontrol i.totaligf_tert if caseset_order==1, group(caseset) or
clogit casecontrol i.totaligf_quart if caseset_order==1, group(caseset) or
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1 & totaligf_quart==1
tab casecontrol if caseset_order==1 & totaligf_quart==2
tab casecontrol if caseset_order==1 & totaligf_quart==3
tab casecontrol if caseset_order==1 & totaligf_quart==4
restore
* Adjusted models: first blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
clogit casecontrol i.totaligf_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
clogit casecontrol i.totaligf_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & totaligf_tert==1
tab casecontrol if caseset_order==1 & totaligf_tert==2
tab casecontrol if caseset_order==1 & totaligf_tert==3
tab casecontrol if caseset_order==1 & totaligf_quart==1
tab casecontrol if caseset_order==1 & totaligf_quart==2
tab casecontrol if caseset_order==1 & totaligf_quart==3
tab casecontrol if caseset_order==1 & totaligf_quart==4
restore
* Adjusted models: last blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset)or
clogit casecontrol i.totaligf_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
clogit casecontrol i.totaligf_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order2==1
tab casecontrol if caseset_order2==1 & totaligf_tert==1
tab casecontrol if caseset_order2==1 & totaligf_tert==2
tab casecontrol if caseset_order2==1 & totaligf_tert==3
tab casecontrol if caseset_order2==1 & totaligf_quart==1
tab casecontrol if caseset_order2==1 & totaligf_quart==2
tab casecontrol if caseset_order2==1 & totaligf_quart==3
tab casecontrol if caseset_order2==1 & totaligf_quart==4
restore
* Adjusted models: excluding diabetes (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_totaligf c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset)or
clogit casecontrol i.totaligf_tert c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
clogit casecontrol i.totaligf_quart c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
* Number of observations
preserve
drop if diabetes_yesno==1
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & insulin_tert==1
tab casecontrol if caseset_order==1 & insulin_tert==2
tab casecontrol if caseset_order==1 & insulin_tert==3
tab casecontrol if caseset_order==1 & totaligf_quart==1
tab casecontrol if caseset_order==1 & totaligf_quart==2
tab casecontrol if caseset_order==1 & totaligf_quart==3
tab casecontrol if caseset_order==1 & totaligf_quart==4
restore
*==============================================================
* IGF-binding protein
*==============================================================
* Out-of-range values set to 1/sqrt(2)
tab igfbp casecontrol if out_of_range_igfbp==1
replace igfbp_est=1/sqrt(2) if out_of_range_igfbp==1
sum igfbp_est if casecontrol==0,d
* Tertiles based on controls from the same cohort
pctile pct5 = igfbp_est if casecontrol==0 & caseset_order==1, nq(3)
list pct5 in 1/3
gen igfbp_tert = igfbp_est
recode igfbp_tert (min/2.867=1)(2.867/5.768=2)(5.768/max=3)
tab igfbp_tert casecontrol if order==1,col
tab igfbp_tert casecontrol if order==1,chi2
* Quartiles based on controls only
_pctile igfbp_est if casecontrol==0 & caseset_order==1, nq(4)
local q1 = r(r1)
local q2 = r(r2)
local q3 = r(r3)
gen igfbp_quart = .
replace igfbp_quart = 1 if igfbp_est <= `q1'
replace igfbp_quart = 2 if igfbp_est > `q1' & igfbp_est <= `q2'
replace igfbp_quart = 3 if igfbp_est > `q2' & igfbp_est <= `q3'
replace igfbp_quart = 4 if igfbp_est > `q3'
tab igfbp_quart casecontrol if caseset_order==1, missing
sum igfbp_est if igfbp_quart==1 & caseset_order==1 & casecontrol==1, d
sum igfbp_est if igfbp_quart==1 & caseset_order==1 & casecontrol==0, d
sum igfbp_est if igfbp_quart==2 & caseset_order==1 & casecontrol==1, d
sum igfbp_est if igfbp_quart==2 & caseset_order==1 & casecontrol==0, d
sum igfbp_est if igfbp_quart==3 & caseset_order==1 & casecontrol==1, d
sum igfbp_est if igfbp_quart==3 & caseset_order==1 & casecontrol==0, d
sum igfbp_est if igfbp_quart==4 & caseset_order==1 & casecontrol==1, d
sum igfbp_est if igfbp_quart==4 & caseset_order==1 & casecontrol==0, d
* Group comparisons
ttest igfbp_est, by(casecontrol)
ttest igfbp_est if caseset_order==1, by(casecontrol) /*First sample*/
ttest igfbp_est if caseset_order2==1, by(casecontrol) /*Last sample*/
drop if fasta_prov==0
ttest total_igf_est if diabetes_yesno==0, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)
sum igfbp_est if casecontrol==1 & caseset_order==1,d
sum igfbp_est if casecontrol==0 & caseset_order==1,d
* Log2 transformation and standardization
gen log_igfbp=log(igfbp_est)
replace log_igfbp=log(igfbp_est)/log(2)
sum log_igfbp
gen logst_igfbp=(log_igfbp-1.884016)/1.213761
sum logst_igfbp, d
* Associations with alcohol consumption and BMI
regress igfbp_est alkosum1 age_cat gender if casecontrol==0
drop if fasta_prov==0
* First blood draw, BMI per 5 units, controls only
regress logst_igfbp bmi5 age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, controls only
regress logst_igfbp bmi age gender if casecontrol==0 & caseset_order==1
* First blood draw, continuous BMI, cases and controls
regress logst_igfbp bmi age gender if caseset_order==1
* Conditional logistic regression: unadjusted, first blood draw
clogit casecontrol c.logst_igfbp if caseset_order==1, group(caseset)or
clogit casecontrol i.igfbp_tert if caseset_order==1, group(caseset) or
clogit casecontrol i.igfbp_quart if caseset_order==1, group(caseset) or
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1 & igfbp_quart==1
tab casecontrol if caseset_order==1 & igfbp_quart==2
tab casecontrol if caseset_order==1 & igfbp_quart==3
tab casecontrol if caseset_order==1 & igfbp_quart==4
restore
* Adjusted models: first blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset)or
clogit casecontrol i.igfbp_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
clogit casecontrol i.igfbp_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & igfbp_tert==1
tab casecontrol if caseset_order==1 & igfbp_tert==2
tab casecontrol if caseset_order==1 & igfbp_tert==3
tab casecontrol if caseset_order==1 & igfbp_quart==1
tab casecontrol if caseset_order==1 & igfbp_quart==2
tab casecontrol if caseset_order==1 & igfbp_quart==3
tab casecontrol if caseset_order==1 & igfbp_quart==4
restore
* Adjusted models: last blood draw (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset)or
clogit casecontrol i.igfbp_tert c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
clogit casecontrol i.igfbp_quart c.bmi_imp ib3.sm_status ib3.utbild2 ib0.diabetes_yesno if caseset_order2==1, group(caseset) or
* Number of observations
preserve
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order2==1
tab casecontrol if caseset_order2==1 & igfbp_tert==1
tab casecontrol if caseset_order2==1 & igfbp_tert==2
tab casecontrol if caseset_order2==1 & igfbp_tert==3
tab casecontrol if caseset_order2==1 & igfbp_quart==1
tab casecontrol if caseset_order2==1 & igfbp_quart==2
tab casecontrol if caseset_order2==1 & igfbp_quart==3
tab casecontrol if caseset_order2==1 & igfbp_quart==4
restore
* Adjusted models: excluding diabetes (mean-imputed BMI; missing-data categories)
clogit casecontrol c.logst_igfbp c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset)or
clogit casecontrol i.igfbp_tert c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
clogit casecontrol i.igfbp_quart c.bmi_imp ib3.sm_status ib3.utbild2 if caseset_order==1 & diabetes_yesno!=1, group(caseset) or
* Number of observations
preserve
drop if diabetes_yesno==1
sort caseset
by caseset: drop if _N==1
tab casecontrol if caseset_order==1
tab casecontrol if caseset_order==1 & insulin_tert==1
tab casecontrol if caseset_order==1 & insulin_tert==2
tab casecontrol if caseset_order==1 & insulin_tert==3
tab casecontrol if caseset_order==1 & igfbp_quart==1
tab casecontrol if caseset_order==1 & igfbp_quart==2
tab casecontrol if caseset_order==1 & igfbp_quart==3
tab casecontrol if caseset_order==1 & igfbp_quart==4
restore
*==============================================================
* Post-hoc power analysis
*==============================================================
sum logst_insulin, d /*Median used as cutoff*/
gen high_insulin = (logst_insulin > -.1079402)
tab high_insulin casecontrol, row col /*Proportion of exposed controls = 0.4752*/
power mcc 0.4752, oratio(1.05) power(0.8) alpha (0.05) /*26,417 cases needed to detect OR 1.05*/
power mcc 0.4752, power(0.8) n(236) /*With 80% power and 236 cases, minimum detectable OR = 1.68*/
