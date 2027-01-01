*============================================================
* Descriptive data
*============================================================
tab casecontrol gender,chi2
tab casecontrol gender if caseset_order==1,chi2

*------------------------------------------------------------
* Body mass index (BMI)
*------------------------------------------------------------
ttest bmi, by(casecontrol)
ttest bmi if caseset_order==1, by(casecontrol)
gen bmi_cat = bmi
recode bmi_cat (min/18.4999=0)(18.5/24.999=1)(25/29.999=2)(30/max=3)
tab bmi_cat casecontrol, chi2
tab bmi_cat casecontrol if caseset_order==1, chi2
* Combine underweight and normal-weight categories due to issues in adjusted analyses
gen bmi_cat2=bmi_cat
recode bmi_cat2 (0=1)
tab casecontrol bmi_cat2,chi2
tab casecontrol bmi_cat2 if caseset_order==1,chi2
* BMI categories using a cutoff of 25
gen bmi_cat3 = bmi_cat2
recode bmi_cat3 (3=2)
tab casecontrol bmi_cat3,chi2
tab casecontrol bmi_cat3 if caseset_order==1,chi2

*------------------------------------------------------------
* Age
*------------------------------------------------------------
ttest age, by(casecontrol)
ttest age if caseset_order==1, by(casecontrol)
sum age if casecontrol==1 & caseset_order==1, d
sum age if casecontrol==0 & caseset_order==1, d
gen age_cat = age
recode age_cat (min/44.999=1)(45/54.999=2)(55/max=3)
tab age_cat casecontrol,chi2
tab age_cat casecontrol if caseset_order==1,chi2

*------------------------------------------------------------
* Smoking
*------------------------------------------------------------
recode sm_status (8888=.)(9999=.)(6666=.)(5555=.)

* Original and revised smoking status classifications
tab sm_status casecontrol,chi2
tab sm_status casecontrol if caseset_order==1,chi2
recode sm_status (4=3)(5=3)
tab sm_status casecontrol,chi2
tab sm_status casecontrol if caseset_order==1,chi2

*------------------------------------------------------------
* Education
*------------------------------------------------------------
gen utbild2 = utbild
recode utbild2 (2=1)(3=2)(4=3)(9999=.)
tab utbild2 casecontrol,chi2
tab utbild2 casecontrol if caseset_order==1,chi2

*------------------------------------------------------------
* Alcohol consumption
*------------------------------------------------------------
ttest alkosum1,by(casecontrol)
ttest alkosum1 if caseset_order==1, by (casecontrol)
sum alkosum1 if casecontrol==1 & caseset_order==1, d
sum alkosum1 if casecontrol==0 & caseset_order==1, d
gen alkosum_cat = alkosum1
replace alkosum_cat=1 if alkosum1<0.1 & alkosum1!=.
replace alkosum_cat=2 if alkosum1>=0.1 & alkosum1<5 &alkosum1!=.
replace alkosum_cat=3 if alkosum1>=5 & alkosum1<15 & alkosum1!=.
replace alkosum_cat=4 if alkosum1>=15 & alkosum1!=.
gen alko_drinks=(alkosum1/12) /*Report as drinks per day; Swedish standard drink = 12 g*/
gen alko_drink_grp =.
replace alko_drink_grp = 1 if alko_drinks >= 0 & alko_drinks <= 1
replace alko_drink_grp = 2 if alko_drinks > 1 & alko_drinks <= 4
replace alko_drink_grp = 3 if alko_drinks > 4
tab alko_drink_grp casecontrol if caseset_order==1, m col

* Alcohol frequency variable used in the full cohort
codebook j1
clonevar alcohol=j1
recode alcohol (6666=.) (9999=.) (8888=.)
label values alcohol alcohol
label define alcohol 1 "Never" 2 "1 time per month or less" 3 "2-4 times per month" 4 "2-3 times per week" 5 "4 times or more per week"
tab alcohol j1, missing

*------------------------------------------------------------
* Time between sampling and diagnosis
* Controls assigned the value of their matched case
*------------------------------------------------------------
sum lag_time,detail
gen lagtime_grp = caseset_lagtime
recode lagtime_grp (min/4.999=1)(5.0/9.999=2)(10.0/14.999=3)(15.0/19.999=4)(20.0/24.999=5)(25.0/29.999=6)
tab lagtime_grp
gen lagtime_grp2 = caseset_lagtime
recode lagtime_grp2 (min/4.999=1)(5.0/9.999=2)(10.0/14.999=3)(15.0/max=4)
tab lagtime_grp2
sum lag_time,d
sum lag_time if caseset_order==1,d
sum lag_time if caseset_order2==1,d

*------------------------------------------------------------
* Tumor characteristics and diagnosis
*------------------------------------------------------------
* Age at PDAC diagnosis
gen age_pdac = age + (diadate - sample_date) / 365.25
sum age_pdac if casecontrol==1
* Tumor size
mean cm if caseset_order==1
sum cm if caseset_order==1,d
/* Cancer stage
0 = 0: Tis, N0, M0
1 = 1A: T1, N0, M0
2 = 1B: T2, N0, M0
3 = 2A: T3, N0, M0
4 = 2B: T1-3, N1, M0
5 = 3: T4, any N, M0
6 = 4: Any T, any T, M1
*/
tab tnm if casecontrol==1 & caseset_order==1, m
gen metastas=tnm
recode metastas (min/5=0) (6=1)
tab metastas if caseset_order==1
* Tumor localization
tab local_new if casecontrol==1 & caseset_order==1
* Surgical treatment
recode surgery (3=0) (4=0)
tab surgery if caseset_order==1
* Diagnostic method: 0=radiology, 1=PAD primary tumor, 2=biopsy primary tumor,
* 3=cytology primary tumor, 4=autopsy, 5=biopsy metastasis, 6=cytology metastasis
tab method if caseset_order==1

*============================================================
* Diabetes definitions and classifications
*============================================================

*------------------------------------------------------------
* Diabetes in NSHDS
*------------------------------------------------------------
recode diabet (9999=.)
tab diabet casecontrol,chi2
tab diabet casecontrol if caseset_order==1,chi2

* Recode if blods0 or blods2 exceeds the diabetes threshold according to WHO standards
* (after checking that none had a fasting time <4 hours)
list fasta_prov diabet blods0 blods2 diabetes if (blods0>=7 | blods2>=12.2)& (blods0!=. | blods2!=.)
gen diabet2 = diabet
replace diabet2=1 if blods0!=. & blods0>=7
replace diabet2=1 if blods2!=. & blods2>=12.2
tab diabet2 casecontrol,chi2
tab diabet2 casecontrol if caseset_order==1,chi2

*------------------------------------------------------------
* DIABNORR: diabetesdiagnos1
* Diabetes according to DIABNORR 
*------------------------------------------------------------

* Four variables for diabetes diagnosis date
gen has_datestim = !missing(diadat_estimat_num) /*Earlier DIABNORR*/
gen has_diag = !missing(diagnosar) /*Earlier DIABNORR*/
gen has_verif = !missing(verif_diadat_num) /*Later DIABNORR*/
gen has_diadiadat = !missing(dia_diadat_first_num) /*Later DIABNORR*/
tab has_datestim has_diag, missing /*Perfect overlap*/

/* Use June 30 of that year when diadat_estimat is missing or does not match diagnosar. 
Example of an individual-level correction: 
replace diadat_estimat_num = date("YYYY-06-30", "YMD") if pancreasid == [ID] */

gen diabetesdiagnos1=.

* Months between diabetes diagnosis and NSHDS participation
* Positive values indicate diabetes diagnosis after participation
gen months_diff = (diadat_estimat_num - sample_date) / 30.4375
gen months_diff2 = (dia_diadat_first_num - sample_date) / 30.4375
gen months_diff3= (verif_diadat_num - sample_date) / 30.4375
sum months_diff months_diff2 months_diff3

* Diabetes diagnosed before NSHDS participation
* 1: Based on diagnosar and estimated date diadat_estimat
replace diabetesdiagnos1=1 if (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7) & (diagnosar!=. & months_diff<=0)

* 2: Based on dia_diadat_first or verif_diadat; use the earliest date
egen diadat_sendiabnorr = rowmin (dia_diadat_first_num verif_diadat_num)
replace diabetesdiagnos1=1 if dia_diagnos_first_num!=. & (diadat_sendiabnorr <= sample_date) & diadat_sendiabnorr!=.
gen months_diff_min = (diadat_sendiabnorr - sample_date) / 30.4375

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
tab diabetesdiagnos1 if caseset_order==1, m 
tab diabetesdiagnos1 casecontrol if caseset_order==1, m

*------------------------------------------------------------
* diabetesdiagnos2: Diabetes according to NSHDS
*------------------------------------------------------------
recode diabet (6666=.)(9999=.)
gen diabetesdiagnos2=.
replace diabetesdiagnos2=1 if diabet==1
replace diabetesdiagnos2=0 if diabet==2
tab diabetesdiagnos2, missing
tab diabetesdiagnos2 if order==1, missing 

*------------------------------------------------------------
* diabetesdiagnos3: Diabetes according to fasting blood glucose or OGTT
* and diabetes diagnosis within one year
*------------------------------------------------------------
replace blods0=. if blods0>25
replace blods2=. if blods2>35
gen diabetesprov=.
replace diabetesprov=1 if (blods0!=. & blods0>=7)
replace diabetesprov=1 if diabetesprov==. & (blods2!=. & blods2>=12.2)
replace diabetesprov=0 if diabetesprov==. & ( (blods0!=. & blods0<7) & (blods2==.))
replace diabetesprov=0 if diabetesprov==. & ( (blods0!=. & blods0<7) & (blods2!=. & blods2<12.2) )
replace diabetesprov=0 if diabetesprov==. & ( (blods2!=. & blods2<12.2) & (blods0==.))
gen diabetesdiagnos3=.
replace diabetesdiagnos3=1 if diabetesprov==1 & (nyverdiag_diabnorr==1 | nyverdiag_diabnorr==2 | nyverdiag_diabnorr==3 | nyverdiag_diabnorr==5 | nyverdiag_diabnorr==7) & (diagnosar!=. & months_diff<=12 & months_diff>0 )
replace diabetesdiagnos3=1 if diabetesprov==1 & (dia_diagnos_first_num!=.) & (diadat_sendiabnorr!=. & months_diff_min<=12 & months_diff_min>0)
replace diabetesdiagnos3=0 if diabetesprov==0
replace diabetesdiagnos3=0 if diabetesprov==1 & diabetesdiagnos1==3
replace diabetesdiagnos3=0 if diabetesprov==1 & diabetesdiagnos1==0
tab diabetesdiagnos3 if order==1, missing

* Date for diabetesdiagnos3: use sample_date if other date variables are missing
egen diabetes3_date = rowfirst (diadat_estimat_num diadat_sendiabnorr sample_date) if diabetesdiagnos3==1

tab diabetesdiagnos1 casecontrol if caseset_order==1, missing
tab diabetesdiagnos2 casecontrol if caseset_order==1, missing
tab diabetesdiagnos3 casecontrol if caseset_order==1, missing

*------------------------------------------------------------
* Combined diabetes classification
*------------------------------------------------------------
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
tab diabetesdiagnos, m 
tab diabetesdiagnos if caseset_order==1,m 
tab casecontrol if (dia_diagnos_first_num==1 | nyverdiag_diabnorr==1) & diabetesdiagnos==1 & caseset_order==1, m 
tab casecontrol if (dia_diagnos_first_num==2 | nyverdiag_diabnorr==2) & diabetesdiagnos==1 & caseset_order==1, m 

* Diabetes at NSHDS participation
tab diabetesdiagnos casecontrol if caseset_order==1, missing 

* Diabetes before PDAC diagnosis
egen diab_date=rowfirst (diadat_estimat_num diadat_sendiabnorr diabetes3_date) 
tab diabetesdiagnos casecontrol if caseset_order==1 & diab_date<diadate 

*------------------------------------------------------------
* New-onset and long-standing diabetes at NSHDS participation
*------------------------------------------------------------
* Time between diabetes diagnosis and sampling
gen time_months = (sample_date - diab_date) / 30.4375
format time_months %9.2f
summ time_months if diabetesdiagnos==1, d
summ time_months if diabetesdiagnos==1 & order==1, d
gen diabetes_longnew=.
replace diabetes_longnew=1 if diabetesdiagnos==1 & time_months<=36
replace diabetes_longnew=2 if diabetesdiagnos==1 & time_months>36
replace diabetes_longnew =0 if diabetesdiagnos==0
replace diabetes_longnew =0 if diabetesdiagnos==2
replace diabetes_longnew =. if diabetesdiagnos==3
tab diabetes_longnew casecontrol if caseset_order==1, m col

* Binary indicator of diabetes at participation
gen diabetes_yesno=.
replace diabetes_yesno=1 if diabetesdiagnos==1
replace diabetes_yesno=0 if diabetesdiagnos==2
replace diabetes_yesno=0 if diabetesdiagnos==0
replace diabetes_yesno=. if diabetesdiagnos==3
replace diabetes_yesno=. if diabetesdiagnos==.

* Descriptive table
tab diabetes_yesno casecontrol if caseset_order==1, m col
tab diabetes_yesno casecontrol if caseset_order==1, chi2

* Diabetes classification excluding type 1 diabetes
gen diabetes_notyp1=.
replace diabetes_notyp1=1 if diabetesdiagnos==1 & (dia_diagnos_first_num!=1 & nyverdiag_diabnorr!=1)
replace diabetes_notyp1=0 if diabetes_notyp1==. & diabetesdiagnos==2
replace diabetes_notyp1=0 if diabetes_notyp1==. & diabetesdiagnos==0
replace diabetes_notyp1=0 if diabetes_notyp1==. & (diabetesdiagnos==1 & dia_diagnos_first_num==1)
replace diabetes_notyp1=0 if diabetes_notyp1==. & (diabetesdiagnos==1 & nyverdiag_diabnorr==1)
replace diabetes_notyp1=. if diabetes_notyp1==. & diabetesdiagnos==3
replace diabetes_notyp1=. if diabetes_notyp1==. & diabetesdiagnos==.
tab diabetes_notyp1 casecontrol if caseset_order==1, m col

*============================================================
* Diabetes at PDAC diagnosis
*============================================================
tab diabetes if caseset_order==1

* Check and reclassify as diabetes if fasting blood glucose >=7 or diabet=1
list diabetes diabet if diabetes!=1 & diabet==1 & casecontrol==1
gen diabetes2 = diabetes
replace diabetes2=1 if diabet==1 & casecontrol==1 
list diabet diabetes2 fbgdia if casecontrol==1 & fbgdia!=. & fbgdia>=7
list diabet diabetes2 fbgdia if casecontrol==1 & fbgdia!=. & fbgdia>=7 & caseset_order==1
replace diabetes2=1 if (casecontrol==1 & fbgdia!=. & fbgdia>=7) 
replace diabetes2=1 if (casecontrol==1 & diabetesdiagnos==1) 
replace diabetes2=1 if (casecontrol==1 & (diabetesdiagnos>1 & diab_date<=diadate))

* Diabetes at PDAC diagnosis according to revised definition
tab diabetes2 if caseset_order2==1 

*============================================================
* Fasting status for protein exposure analyses
*============================================================
tab fasta_prov casecontrol if caseset_order==1
* Exclude samples with fasting time <4 hours from risk estimates and plots involving protein exposures
drop if fasta_prov==0

*============================================================
* Table 1: Participant characteristics
*============================================================
tab casecontrol gender if caseset_order==1, chi2
ttest age if caseset_order==1 , by(casecontrol)
tab age_cat casecontrol if caseset_order==1,chi2
tab diabetes_yesno casecontrol if caseset_order==1, m col
tab diabetes_yesno casecontrol if caseset_order==1, chi2
tab diabetes_notyp1 casecontrol if caseset_order==1, m col
tab bmi_cat casecontrol if caseset_order==1, m col
tab bmi_cat casecontrol if caseset_order==1, chi2
tab sm_status casecontrol if caseset_order==1, m col
tab sm_status casecontrol if caseset_order==1, chi2
tab alcohol casecontrol if caseset_order==1, m col
tab utbild2 casecontrol if caseset_order==1, m col
tab utbild2 casecontrol if caseset_order==1, chi2

*============================================================
* Table 2: Tumor and diagnosis characteristics
*============================================================
sum lag_time if caseset_order==1,d
sum lag_time if caseset_order2==1,d
sum age_pdac if caseset_order==1
sum cm if caseset_order==1,d
/* Cancer stage
0 = 0: Tis, N0, M0
1 = 1A: T1, N0, M0
2 = 1B: T2, N0, M0
3 = 2A: T3, N0, M0
4 = 2B: T1-3, N1, M0
5 = 3: T4, any N, M0
6 = 4: Any T, any T, M1
*/
tab tnm if casecontrol==1 & caseset_order==1, m
tab local_new if casecontrol==1 & caseset_order==1, m
tab surgery if casecontrol==1 & caseset_order==1, m
* Diagnostic method: 0=radiology, 1=PAD primary tumor, 2=biopsy primary tumor,
* 3=cytology primary tumor, 4=autopsy, 5=biopsy metastasis, 6=cytology metastasis
tab method if caseset_order==1 & casecontrol==1, m
tab diabetes2 if casecontrol==1 & caseset_order2==1, m /*73 PDAC patients with diabetes at diagnosis*/
