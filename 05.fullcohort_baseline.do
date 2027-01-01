*============================================================
* Measurement order and diagnosis timing
*============================================================
* The original measurement variable may not start at 1 after data cleaning
bys pancreasid: egen min_m = min(measurement)
gen order = measurement - min_m + 1

* Reverse order to identify the last available measurement
bys pancreasid: egen max_m=max(measurement)
gen order_last = max_m - measurement + 1

* Identify PDAC diagnoses before NSHDS participation
* Convert date strings to Stata dates
gen diadat_c25_num = date(diadat_c25, "YMD")
gen q_date_num = date(q_date, "YMD")
format diadat_c25_num q_date_num %td
* Indicator for diagnosis before sampling
gen diag_before_nshds = (diadat_c25_num < q_date_num)
label define yesno 0 "After participation" 1 "Before participation"
label values diag_before_nshds yesno
tab diag_before_nshds if case_c25==1 & order==1 & _merge==3

* Case ascertainment by registry
tab registry if case_c25==1 & order==1 & diag_before_nshds==0
* PAR only
list dor_diadat if case_c25==1 & order==1 & registry =="PAR" & dor_diadat=="NA" & diag_before_nshds==0
* PAR and DOR
list dor_diadat if case_c25==1 & order==1 & registry =="PAR" & dor_diadat!="NA" & diag_before_nshds==0

*============================================================
* Registry coverage and follow-up
*============================================================
/* Last dates of registry coverage:
Regional cancer registry: December 2024 (extraction February 2025)
National cancer registry: December 2019
PAR: December 2022
DOR: December 2022
*/
* Diagnoses after 2022
gen cutoff = date("2022-12-31", "YMD")
gen diag_after_2022 = (diadat_c25_num > cutoff)
label define after2022 0 "Through 2022" 1 "After 2022"
label values diag_after_2022 after2022
tab diag_after_2022 if case_c25==1 & order==1

* Diagnoses after the case-control study end date
gen cutoff2 = date("2018-01-31", "YMD")
gen diag_after_2018 = (diadat_c25_num > cutoff2)
label define after2018 0 "Before 2018" 1 "After 2018"
label values diag_after_2018 after2018
tab diag_after_2018 if case_c25==1 & order==1

* Death dates are also available for controls; follow-up ends at censoring
* Convert updated death date string to Stata date
gen dodat_2024_num = date(dodat_2024, "YMD")
format dodat_2024_num

* Censor all participants at December 31, 2024
drop end_FU
gen end_FU=td(31dec2024)
format end_FU %d
* Last follow-up date for cases and controls
drop ldof
egen ldof_case=rowmin(diadat_c25_num end_FU dodat_2024_num death_date death_date_soc)
format ldof_case %d
egen ldof_control=rowmin(end_FU dodat_2024_num death_date death_date_soc)
format ldof_control %d
* Follow-up time in years
drop fu_time
gen fu_time=.
replace fu_time=((ldof_case-meas_date)/365.25) if case_c25==1
replace fu_time=((ldof_control-meas_date)/365.25) if case_c25==0

* Median follow-up time: reverse event indicator
gen rev_fail=1-case_c25 /*Cases are considered events*/
tab rev_fail
stset fu_time, failure(rev_fail==1)
sts graph, survival
stsum, by(rev_fail)
stsum if order==1, by(rev_fail)
stsum if order_last==1, by(rev_fail)

*============================================================
* Metabolic variables: cleaning and standardization
*============================================================
* BMI
sum bmi_mod
replace bmi_mod=. if bmi_mod<15
replace bmi_mod=. if bmi_mod>70
egen std_bmi=std(bmi_mod)
* BMI categories
gen bmi_cat = bmi_mod
recode bmi_cat (min/18.4999=0)(18.5/24.999=1)(25/29.999=2)(30/max=3)
tab bmi_cat
tab bmi_cat if order==1,missing
* Combine underweight and normal-weight categories due to issues in adjusted analyses
gen bmi_cat2=bmi_cat
recode bmi_cat2 (0=1)
tab bmi_cat2
tab bmi_cat2 if order==1,m

* Triglycerides
replace stg = regexr(stg, ",", ".")
destring stg, replace
sum stg
replace stg=. if stg<0.15
replace stg=. if stg>20
sum stg
ci means stg if order==1
* Log2 transformation and standardization
gen log_stg=log(stg)
replace log_stg=log(stg)/log(2)
sum log_stg
egen std_stg = std(log_stg)
sum std_stg

* HDL cholesterol
replace hdl = regexr(hdl, ",", ".")
destring hdl, replace
sum hdl
replace hdl=. if hdl>7
replace hdl=. if hdl<0.15
sum hdl
ci means hdl if order==1
gen log_hdl=log(hdl)
replace log_hdl=log(hdl)/log(2)
sum log_hdl
egen std_hdl = std(log_hdl)
sum std_hdl

* LDL cholesterol
replace ldl = regexr(ldl, ",", ".")
destring ldl, replace
sum ldl
ci means ldl if order==1
gen log_ldl=log(ldl)
replace log_ldl=log(ldl)/log(2)
sum log_ldl
egen std_ldl = std(log_ldl)
sum std_ldl

* Total cholesterol
replace skol = regexr(skol, ",", ".")
destring skol, replace
sum skol
replace skol=. if skol<0.5
replace skol=. if skol>15
sum skol
ci means skol if order==1
gen log_skol=log(skol)
replace log_skol=log(skol)/log(2)
sum log_skol
egen std_skol = std(log_skol)
sum std_skol

* Fasting blood glucose
replace blods0 = regexr(blods0, ",", ".")
destring blods0, replace
sum blods0
replace blods0=. if blods0>25
replace blods0=. if blods0<1
sum blods0
ci means blods0 if order==1
gen log_blods0=log(blods0)
replace log_blods0=log(blods0)/log(2)
sum log_blods0
egen std_blods0 = std(log_blods0)
sum std_blods0

* Oral glucose tolerance test
replace blods2 = regexr(blods2, ",", ".")
destring blods2, replace
sum blods2
replace blods2=. if blods2>35
replace blods2=. if blods2<1
sum blods2

* Age categories
gen age_cat = age
recode age_cat (min/44.999=1)(45/54.999=2)(55/max=3)

*============================================================
* Alcohol and smoking variables
*============================================================
* Alcohol frequency variable from question j1
codebook j1
clonevar alcohol=j1
recode alcohol (6666=.) (9999=.) (8888=.)
label values alcohol alcohol
label define alcohol 1 "Never" 2 "1 time per month or less" 3 "2-4 times per month" 4 "2-3 times per week" 5 "4 times or more per week"
tab alcohol j1, missing

* Smoking status and related variables
recode sm_status (8888=.)(9999=.)(6666=.)(5555=.)
recode sm_status (4=3)(5=3)
tab sm_status if order==1, m

*============================================================
* Diabetes classification
*============================================================
* Convert DIABNORR diagnosis dates
gen diadat_estimat_num=date(diadat_estimat, "YMD")
gen verif_diadat_num=date(verif_dat, "YMD")
gen dia_diadat_first_num=date(dia_diadat_first, "YMD")
format diadat_estimat_num verif_diadat_num dia_diadat_first_num %d

* DIABNORR date availability
gen has_datestim = !missing(diadat_estimat_num) /*Earlier DIABNORR*/
gen has_diag = !missing(diagnosar) /*Earlier DIABNORR*/
gen has_verif = !missing(verif_diadat_num) /*Later DIABNORR*/
gen has_diadiadat = !missing(dia_diadat_first_num) /*Later DIABNORR*/
tab has_datestim has_diag, missing
* Substitute June 30 when estimated date is missing or inconsistent with diagnosis year
/* Example of an individual-level correction:
replace diadat_estimat_num = date("YYYY-06-30", "YMD") if pancreasid == [ID] */
format diadat_estimat_num %d
tab has_diadiadat has_verif if order==1 & lopnr!=.

gen diabetesdiagnos1=.
* Months between diagnosis and participation; positive = diagnosis after participation
gen months_diff = (diadat_estimat_num - meas_date) / 30.4375
gen months_diff2 = (dia_diadat_first_num - meas_date) / 30.4375
gen months_diff3= (verif_diadat_num - meas_date) / 30.4375
sum months_diff months_diff2 months_diff3
* Diabetes before participation, using earlier DIABNORR date
replace diabetesdiagnos1=1 if (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7) & (diagnosar!=. & months_diff<=0)
* Diabetes before participation, using earliest later DIABNORR date
egen diadat_sendiabnorr = rowmin (dia_diadat_first_num verif_diadat_num)
replace diabetesdiagnos1=1 if dia_diagnos_first_num!=. & (diadat_sendiabnorr <= meas_date) & diadat_sendiabnorr!=.
gen months_diff_min = (diadat_sendiabnorr - meas_date) / 30.4375
* Diabetes diagnosed within one year after participation
replace diabetesdiagnos1=2 if (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7) & (diagnosar!=. & months_diff<=12 & months_diff>0 )
replace diabetesdiagnos1=2 if dia_diagnos_first_num!=. & (diadat_sendiabnorr!=. & months_diff_min<=12 & months_diff_min>0)
* Diabetes diagnosed later
replace diabetesdiagnos1=3 if (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7) & (diagnosar!=. & months_diff>12 )
replace diabetesdiagnos1=3 if dia_diagnos_first_num!=. & (diadat_sendiabnorr!=. & months_diff_min>12)
* Diabetes with unknown diagnosis date
replace diabetesdiagnos1=4 if (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7 | dia_diagnos_first_num!=.) & (diagnosar==. & diadat_estimat_num==. & dia_diadat_first_num==. & verif_diadat_num==.)
* No diabetes
replace diabetesdiagnos1=0 if (nyverdiag_diabnorr==4 | nyverdiag_diabnorr==6 | nyverdiag_diabnorr==8) & (dia_diagnos_first_num==.)
tab diabetesdiagnos1, m
tab diabetesdiagnos1 if order==1, m
tab diabetesdiagnos1 case_c25 if order==1, m

* Diabetes according to NSHDS
recode diabet (6666=.)(9999=.)
gen diabetesdiagnos2=.
replace diabetesdiagnos2=1 if diabet==1
replace diabetesdiagnos2=0 if diabet==2
tab diabetesdiagnos2, missing
tab diabetesdiagnos2 if order==1, missing

* Diabetes according to glucose/OGTT and diagnosis within one year
replace blods0=. if blods0>25
replace blods2=. if blods2>35
gen diabetesprov=.
replace diabetesprov=1 if (blods0!=. & blods0>=7) | (blods2!=. & blods2>=12.2)
replace diabetesprov=0 if diabetesprov==. & ( (blods0!=. & blods0<7) & (blods2==.))
replace diabetesprov=0 if diabetesprov==. & ( (blods0!=. & blods0<7) & (blods2!=. & blods2<12.2) )
replace diabetesprov=0 if diabetesprov==. & ( (blods2!=. & blods2<12.2) & (blods0==.))
gen diabetesdiagnos3=.
replace diabetesdiagnos3=1 if diabetesprov==1 & (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7) & (diagnosar!=. & months_diff<=12 & months_diff>0 )
replace diabetesdiagnos3=1 if diabetesprov==1 & (dia_diagnos_first_num!=.) & (diadat_sendiabnorr!=. & months_diff_min<=12 & months_diff_min>0)
replace diabetesdiagnos3=0 if diabetesprov==0
replace diabetesdiagnos3=0 if diabetesprov==1 & diabetesdiagnos1==3
replace diabetesdiagnos3=0 if diabetesprov==1 & diabetesdiagnos1==0
replace diabetesdiagnos3=0 if diabetesprov==. & diabetesdiagnos1==3
replace diabetesdiagnos3=0 if diabetesprov==. & diabetesdiagnos1==0
tab diabetesdiagnos3 if order==1, missing
* Use sampling date if other diagnosis dates are missing
egen diabetes3_date = rowfirst (diadat_estimat_num diadat_sendiabnorr meas_date) if diabetesdiagnos3==1

tab diabetesdiagnos1 case_c25 if order==1, missing
tab diabetesdiagnos2 case_c25 if order==1, missing
tab diabetesdiagnos3 case_c25 if order==1, missing

* Combined diabetes classification
gen diabetesdiagnos = .
replace diabetesdiagnos = 1 if (diabetesdiagnos==. & diabetesdiagnos1==1)
replace diabetesdiagnos = 1 if (diabetesdiagnos==. & diabetesdiagnos2==1 & diabetesdiagnos1==.)
replace diabetesdiagnos = 1 if (diabetesdiagnos==. & diabetesdiagnos2==1 & diabetesdiagnos1==2)
replace diabetesdiagnos = 1 if (diabetesdiagnos==. & diabetesdiagnos2==1 & diabetesdiagnos1==3)
replace diabetesdiagnos = 1 if (diabetesdiagnos==. & diabetesdiagnos2==1 & diabetesdiagnos1==4)
replace diabetesdiagnos = 1 if (diabetesdiagnos==. & diabetesdiagnos3==1)
replace diabetesdiagnos = 2 if (diabetesdiagnos==. & diabetesdiagnos1==2 & diabetesdiagnos3!=1)
replace diabetesdiagnos = 2 if (diabetesdiagnos==. & diabetesdiagnos1==3)
replace diabetesdiagnos = 3 if (diabetesdiagnos==. & diabetesdiagnos1==4 & diabetesdiagnos2!=1 & diabetesdiagnos3!=1)
replace diabetesdiagnos = 0 if (diabetesdiagnos==. & diabetesdiagnos1==0)
replace diabetesdiagnos = 0 if (diabetesdiagnos==. & diabetesdiagnos1==. & diabetesdiagnos2==0 & diabetesdiagnos3==0)
replace diabetesdiagnos = . if (diabetesdiagnos==. & diabetesdiagnos1==. & diabetesdiagnos2==. & diabetesdiagnos3==.)
tab diabetesdiagnos, m
tab diabetesdiagnos if order==1,m
tab case_c25 if (dia_diagnos_first_num==1 | nyverdiag_diabnorr==1) & diabetesdiagnos==1 & order==1
tab case_c25 if (dia_diagnos_first_num==2 | nyverdiag_diabnorr==2) & diabetesdiagnos==1 & order==1

* Timing of diabetes relative to PDAC diagnosis
egen diab_date=rowfirst (diadat_estimat_num diadat_sendiabnorr diabetes3_date)
list diadat_c25 meas_date diagnosar diadat_estimat dia_diadat_first verif_dat if case_c25==1 & diabetesdiagnos==1 & order==1
list diadat_c25 meas_date diagnosar diadat_estimat dia_diadat_first verif_dat if case_c25==1 & diabetesdiagnos==2 & order==1
gen diab_after_pdac=.
replace diab_after_pdac=1 if diab_date>diadat_c25_num & diabetesdiagnos==2 & case_c25==1
replace diab_after_pdac=0 if diab_date<diadat_c25_num& diabetesdiagnos==2 & case_c25==1
tab diab_after_pdac if order==1
* Diabetes at NSHDS participation
tab diabetesdiagnos case_c25 if order==1, missing
* Diabetes before PDAC diagnosis
tab diabetesdiagnos case_c25 if order==1 & diab_date<diadat_c25_num

* Binary diabetes indicator
gen diabetes_yesno=.
replace diabetes_yesno=1 if diabetesdiagnos==1
replace diabetes_yesno=0 if diabetesdiagnos==2
replace diabetes_yesno=0 if diabetesdiagnos==0
replace diabetes_yesno=. if diabetesdiagnos==3
replace diabetes_yesno=. if diabetesdiagnos==.
tab diabetes_yesno case_c25 if order==1, m col

* Excluding type 1 diabetes
gen diabetes_notyp1=.
replace diabetes_notyp1=1 if diabetesdiagnos==1 & (dia_diagnos_first_num!=1 & nyverdiag_diabnorr!=1)
replace diabetes_notyp1=0 if diabetes_notyp1==. & diabetesdiagnos==2
replace diabetes_notyp1=0 if diabetes_notyp1==. & diabetesdiagnos==0
replace diabetes_notyp1=0 if diabetes_notyp1==. & (diabetesdiagnos==1 & dia_diagnos_first_num==1)
replace diabetes_notyp1=0 if diabetes_notyp1==. & (diabetesdiagnos==1 & nyverdiag_diabnorr==1)
replace diabetes_notyp1=. if diabetes_notyp1==. & diabetesdiagnos==3
replace diabetes_notyp1=. if diabetes_notyp1==. & diabetesdiagnos==.
tab diabetes_notyp1 case_c25 if order==1, m col

* New-onset and long-standing diabetes (36-month cutoff)
gen time_months = (meas_date - diab_date) / 30.4375
format time_months %9.2f
summ time_months if diabetesdiagnos==1, d
summ time_months if diabetesdiagnos==1 & order==1, d
gen diabetes_longnew=.
replace diabetes_longnew=1 if diabetesdiagnos==1 & time_months<=36
replace diabetes_longnew=2 if diabetesdiagnos==1 & time_months>36
replace diabetes_longnew =0 if diabetesdiagnos==0
replace diabetes_longnew =0 if diabetesdiagnos==2
replace diabetes_longnew =. if diabetesdiagnos==3
tab diabetes_longnew case_c25 if order==1, m col
* Excluding type 1 diabetes
gen diabetes_longnew_notyp1=.
replace diabetes_longnew_notyp1=1 if diabetes_notyp1==1 & time_months<=36
replace diabetes_longnew_notyp1=2 if diabetes_notyp1==1 & time_months>36
replace diabetes_longnew_notyp1=0 if diabetes_notyp1==0
tab diabetes_longnew_notyp1 case_c25 if order==1, m col

*============================================================
* Baseline characteristics
*============================================================
* Full cohort
tab gender if order==1
sum age if order==1,d
tab diabetes_yesno if order==1, m
tab diabetes_notyp1 if order==1, m
tab diabetes_longnew if diabetes_yesno==1 & order==1, m
tab diabetes_longnew_notyp1 if diabetes_notyp1==1 & order==1, m
tab bmi_cat if order==1, m
sum blods0 if order==1
sum hdl if order==1
sum ldl if order==1
sum skol if order==1
sum stg if order==1
tab sm_status if order==1, m
tab alcohol if order==1, m

* Cases in the cohort; exclude cases diagnosed before first NSHDS participation
drop if diag_before_nshds==1 & case_c25==1 & order==1
tab gender case_c25 if order==1, col
sum age if order==1 & case_c25, d
destring age_c25, replace force
sum age_c25 if case_c25==1 & order==1, d
tab diabetes_yesno case_c25 if order==1, m
tab diabetes_notyp1 case_c25 if order==1, m
tab diabetes_longnew case_c25 if diabetes_yesno==1 & order==1, m
tab diabetes_longnew_notyp1 case_c25 if diabetes_notyp1==1 & order==1, m
tab bmi_cat case_c25 if order==1, m
sum blods0 if order==1 & case_c25==1
sum hdl if order==1 & case_c25==1
sum ldl if order==1 & case_c25==1
sum skol if order==1 & case_c25==1
sum stg if order==1 & case_c25==1
tab sm_status if order==1 & case_c25==1, m
tab alcohol if order==1 & case_c25==1, m

*============================================================
* Diabetes diagnosis relative to PDAC and ever-diabetes status
*============================================================
* Diabetes diagnosed within five years before PDAC
gen months_dm_pdac = ( diadat_c25_num - diab_date) / 30.4375
bysort pancreasid: gen id_tag = _n == 1
list pancreasid order diabetesdiagnos diabetesdiagnos1 diabetesdiagnos2 diabetesdiagnos3 meas_date months_dm_pdac diab_date diadat_c25_num if months_dm_pdac<60 & diab_after_pdac==0 & id_tag == 1

* Unique individuals ever diagnosed with diabetes during follow-up
bysort pancreasid: egen ever_diabetes = max(diabetes_yesno == 1)
count if ever_diabetes==1 & id_tag==1
count if ever_diabetes==0 & id_tag==1
* Ever-diabetes cases identified as type 1 diabetes
count if ever_diabetes==1 & id_tag==1 & (dia_diagnos_first_num==1 | nyverdiag_diabnorr==1)
