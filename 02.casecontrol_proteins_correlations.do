*============================================================
* Fasting status
*============================================================
tab fasta_prov casecontrol if caseset_order==1
* Exclude individuals with fasting time <4 hours from protein exposure analyses and plots
drop if fasta_prov==0

*============================================================
* Insulin
*============================================================
* Out-of-range values set to 2.95/sqrt(2)
tab insulin casecontrol if out_of_range_insulin==1
replace insulin_est=2.95/sqrt(2) if out_of_range_insulin==1
sum insulin_est if casecontrol==0,d

* Group comparisons: first and last samples
ttest insulin_est if caseset_order==1, by(casecontrol) /*First sample*/
ttest insulin_est if caseset_order2==1, by(casecontrol) /*Last sample*/

* Subgroup comparisons, excluding nonfasting samples and individuals with diabetes
* Includes all sampling occasions
drop if fasta_prov==0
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

*============================================================
* C-peptide
*============================================================
* No values out of range
tab cp casecontrol if out_of_range_cp==1
sum cp_est if casecontrol==0,d

* Group comparisons: all, first, and last samples
ttest cp_est, by(casecontrol)
ttest cp_est if caseset_order==1, by (casecontrol) /*First sample*/
ttest cp_est if caseset_order2==1, by (casecontrol) /*Last sample*/

* Subgroup comparisons, excluding nonfasting samples and individuals with diabetes
* Includes all sampling occasions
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
sum logst_cp

*============================================================
* Free IGF
*============================================================
* Out-of-range values set to 0.26/sqrt(2)
tab free_igf casecontrol if out_of_range_freeigf==1
replace free_igf_est=0.26/sqrt(2) if out_of_range_freeigf==1
sum free_igf_est if casecontrol==0,d

* Group comparisons: all, first, and last samples
ttest free_igf_est, by(casecontrol)
ttest free_igf_est if caseset_order==1, by (casecontrol) /*First sample*/
ttest free_igf_est if caseset_order2==1, by (casecontrol) /*Last sample*/

* Subgroup comparisons, excluding nonfasting samples and individuals with diabetes
* Includes all sampling occasions
drop if fasta_prov==0
ttest free_igf_est if diabetes_yesno==0, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest free_igf_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)

* Log2 transformation and standardization
gen log_freeigf=log(free_igf_est)
replace log_freeigf=log(free_igf_est)/log(2)
sum log_freeigf
gen logst_freeigf=(log_freeigf-(-0.1629234))/1.767045
sum logst_freeigf

*============================================================
* Total IGF
*============================================================
* No values out of range
tab total_igf casecontrol if out_of_range_totaligf==1
sum total_igf_est if casecontrol==0,d

* Group comparisons: all, first, and last samples
ttest total_igf_est, by(casecontrol)
ttest total_igf_est if caseset_order==1, by (casecontrol) /*First sample*/
ttest total_igf_est if caseset_order2==1, by (casecontrol) /*Last sample*/

* Subgroup comparisons, excluding nonfasting samples and individuals with diabetes
* Includes all sampling occasions
drop if fasta_prov==0
ttest total_igf_est if diabetes_yesno==0, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest total_igf_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)

* Log2 transformation and standardization
gen log_totaligf=log(total_igf_est)
replace log_totaligf=log(total_igf_est)/log(2)
sum log_totaligf
gen logst_totaligf=(log_totaligf-7.69572)/0.6044483
sum logst_totaligf

*============================================================
* IGF-binding protein
*============================================================
* Out-of-range values set to 1/sqrt(2)
tab igfbp casecontrol if out_of_range_igfbp==1
replace igfbp_est=1/sqrt(2) if out_of_range_igfbp==1
sum igfbp_est if casecontrol==0,d

* Group comparisons: all, first, and last samples
ttest igfbp_est, by(casecontrol)
ttest igfbp_est if caseset_order==1, by (casecontrol) /*First sample*/
ttest igfbp_est if caseset_order2==1, by (casecontrol) /*Last sample*/

* Subgroup comparisons, excluding nonfasting samples and individuals with diabetes
* Includes all sampling occasions
drop if fasta_prov==0
ttest igfbp_est if diabetes_yesno==0, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & age_cat==1, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & age_cat==2, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & age_cat==3, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & lagtime_grp2<3, by(casecontrol)
ttest igfbp_est if diabetes_yesno==0 & lagtime_grp2==1, by(casecontrol)

* Log2 transformation and standardization
gen log_igfbp=log(igfbp_est)
replace log_igfbp=log(igfbp_est)/log(2)
sum log_igfbp
gen logst_igfbp=(log_igfbp-1.884016)/1.213761
sum logst_igfbp

*============================================================
* Correlations between protein measurements
*============================================================
correlate insulin_est cp_est free_igf_est total_igf_est igfbp_est
