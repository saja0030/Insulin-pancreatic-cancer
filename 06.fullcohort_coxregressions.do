*============================================================
* Cox regression with time-varying exposures
*============================================================
* Exclude any cases diagnosed before first NSHDS participation
drop if diag_before_nshds==1 & case_c25==1 & order==1

* Each measurement contributes an interval for its participant
* Determine the last day of follow-up
gen ldof = .
replace ldof = ldof_case if case_c25 == 1
replace ldof = ldof_control if case_c25 == 0
format ldof %td

* End each interval at the next measurement or last follow-up date
sort pancreasid meas_date
by pancreasid: gen next_meas_date = meas_date[_n+1]
format next_meas_date %td
egen stop_date = rowmin(next_meas_date ldof)
format next_meas_date stop_date %td
* Interval-specific follow-up time
gen fu_time_tv = (stop_date - meas_date)/365.25
summ fu_time_tv
sum fu_time_tv, d

* Exclude one control with a death date before participation
drop if pancreasid==x
* Exclude intervals with negative follow-up time
drop if fu_time_tv<0

* Event indicator: PDAC diagnosis at the end of the interval
gen event = (case_c25==1 & stop_date == diadat_c25_num)

* Survival-time declaration with entry at measurement date
stset stop_date, failure(event == 1) enter(time meas_date) id(pancreasid)


*============================================================
* Main models adjusted for age, gender and smoking
*============================================================
* Person-years across follow-up intervals
gen py = (_t - _t0) / 365.25

* BMI
stcox std_bmi gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/

* Diabetes, excluding type 1 diabetes
stcox diabetes_notyp1 gender age sm_status, vce(cluster pancreasid)
preserve
collapse (sum) person_years=py (sum) events=_d, by(diabetes_notyp1)
list, clean
restore
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/

* New-onset and long-standing diabetes, excluding type 1 diabetes
stcox i.diabetes_longnew_notyp1 gender age sm_status, vce(cluster pancreasid)
preserve
collapse (sum) person_years=py (sum) events=_d, by(diabetes_longnew_notyp1)
list, clean
restore
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/

* Fasting glucose
stcox std_blods0 gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/

* HDL cholesterol
stcox std_hdl gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/

* LDL cholesterol
stcox std_ldl gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*No gender PH violation noted*/

* Total cholesterol
stcox std_skol gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/

* Triglycerides
stcox std_stg gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/


*============================================================
* Sensitivity analysis: exclude cases diagnosed within 3 years
* Adjusted for age, gender and smoking
*============================================================
stcox std_bmi gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

stcox diabetes_notyp1 gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
preserve
collapse (sum) person_years=py (sum) events=_d, by(diabetes_notyp1)
list, clean
restore

stcox i.diabetes_longnew_notyp1 gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
preserve
collapse (sum) person_years=py (sum) events=_d, by(diabetes_longnew_notyp1)
list, clean
restore

stcox std_blods0 gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

stcox std_hdl gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

stcox std_ldl gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

stcox std_skol gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

stcox std_stg gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

*============================================================
* Triglyceride-glucose (TyG) index
*============================================================
* Conversion factors from mmol/L to mg/dL
gen tyg = ln(((stg*88.57)*(blods0*18))/2)
egen std_tyg=std(tyg)

* Standardized TyG index
stcox std_tyg gender age sm_status, vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
estat phtest, detail /*Gender PH violation noted; stratification did not materially change results*/
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1

* Excluding cases diagnosed within 3 years
stcox tyg gender age sm_status if !(fu_time < 3 & case_c25 == 1), vce(cluster pancreasid)
quietly summarize py if e(sample)
display "Person-years = " r(sum)
count if e(sample) & _d == 1
