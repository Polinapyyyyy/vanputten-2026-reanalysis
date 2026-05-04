"""
Reproduction code for Matters Arising on van Putten et al. (2026)

Paper:  van Putten et al., "Real-world clinical utility of tumor whole-genome
        sequencing in solid cancers", Nature Medicine 32, 1286-1295 (2026).
        DOI: 10.1038/s41591-026-04280-2

Author: Polina Shilo, MD MSc (polinashilo0@gmail.com)

This script reproduces the published HRs in Fig. 5 exactly and performs
sensitivity analyses for immortal-time bias (Schoenfeld test, follow-up-window
stratification, eligibility-landmark sweep with covariate adjustment).

Required data: Supplementary tables of the original article. Download from
the Nature Medicine article page and place in the same directory:
  - 41591_2026_4280_MOESM3_ESM.xlsx (Supplementary Tables 1-7)

Required Python packages:
  pandas, openpyxl, numpy, lifelines, matplotlib

Usage:
  python reproduce_analysis.py
"""

import pandas as pd
import numpy as np
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# LOAD DATA
# ============================================================

DATA_FILE = '41591_2026_4280_MOESM3_ESM.xlsx'

print("Loading supplementary tables...")
os_df = pd.read_excel(DATA_FILE, sheet_name='7. Overall survival')
chars = pd.read_excel(DATA_FILE, sheet_name='1B. Feasibility and TAT')
chars = chars.rename(columns={
    'Age (in years) at WGS result date (or WGS request date if no result)': 'Age'
})

# Merge baseline characteristics with OS data
m = os_df.merge(chars[['SampleID', 'Sex', 'Age']], on='SampleID', how='left')

# Construct exposure indicators
m['BIT_post'] = (m['Biomarker informed posttreatment'] == 'YES').astype(int)
m['BIT_pre']  = (m['Biomarker informed pretreatment']  == 'YES').astype(int)
m['Sex_F']    = (m['Sex'] == 'F').astype(int)
m['DC_known'] = (m['Diagnosis category'] == 'Known primary tumour').astype(int)

# Analytic cohort: actionable+, alive at WGS, baseline complete
m_a = m.dropna(subset=['Overall_survival_days','Event','Age','Sex'])
m_a = m_a[m_a['Actionable biomarkers'] > 0]
m_a = m_a[m_a['Overall_survival_days'] >= 0]

print(f"Analytic cohort n = {len(m_a)} (BIT+ {m_a['BIT_post'].sum()}, "
      f"BIT- {len(m_a)-m_a['BIT_post'].sum()})")

# ============================================================
# SECTION 1: REPRODUCTION OF PUBLISHED FIG 5 HRs
# ============================================================

print("\n" + "="*70)
print("REPRODUCTION OF PUBLISHED HAZARD RATIOS")
print("="*70)

# Fig 5a: BIT+ vs BIT- (full actionable cohort)
fit = m_a[['Overall_survival_days','Event','BIT_post']].astype(float)
cph = CoxPHFitter(); cph.fit(fit, 'Overall_survival_days', 'Event')
r = cph.summary.loc['BIT_post']
print(f"\nFig 5a (BIT+ vs BIT-): "
      f"HR = {r['exp(coef)']:.3f} ({r['exp(coef) lower 95%']:.2f}-"
      f"{r['exp(coef) upper 95%']:.2f}, p = {r['p']:.3f})")
print(f"  Paper-reported: 0.78 (0.63-0.96, p = 0.019)")

# Fig 5b: BIT+ vs BIT-Rx- (full actionable cohort, comparator = no systemic Rx)
sub_5b = m_a[(m_a['BIT_post']==1) | ((m_a['BIT_post']==0) & (m_a['Posttreatments']==0))].copy()
fit5b = sub_5b[['Overall_survival_days','Event','BIT_post']].astype(float)
cph_5b = CoxPHFitter(); cph_5b.fit(fit5b, 'Overall_survival_days', 'Event')
r5b = cph_5b.summary.loc['BIT_post']
print(f"\nFig 5b (BIT+ vs BIT-Rx-): "
      f"HR = {r5b['exp(coef)']:.3f} ({r5b['exp(coef) lower 95%']:.2f}-"
      f"{r5b['exp(coef) upper 95%']:.2f}, p = {r5b['p']:.3f})")
print(f"  Paper-reported: 0.60 (0.47-0.78)")

# Fig 5c subgroup: BIT+ vs BIT-Rx+ (no prior systemic therapy)
sub_naive = m_a[m_a['Pretreatments']==0].copy()
sub_5c = sub_naive[(sub_naive['BIT_post']==1) | 
                   ((sub_naive['BIT_post']==0) & (sub_naive['Posttreatments']>0))].copy()
fit5c = sub_5c[['Overall_survival_days','Event','BIT_post']].astype(float)
cph_5c = CoxPHFitter(); cph_5c.fit(fit5c, 'Overall_survival_days', 'Event')
r5c = cph_5c.summary.loc['BIT_post']
print(f"\nFig 5c subgroup (BIT+ vs BIT-Rx+, no prior systemic Rx): "
      f"HR = {r5c['exp(coef)']:.3f} ({r5c['exp(coef) lower 95%']:.2f}-"
      f"{r5c['exp(coef) upper 95%']:.2f}, p = {r5c['p']:.3f})")
print(f"  Paper-reported: 0.52 (0.29-0.92)")

# Median OS by group (Fig 5a)
def median_os(s):
    if len(s) == 0: return None
    kmf = KaplanMeierFitter()
    kmf.fit(s['Overall_survival_days'], s['Event'])
    return float(kmf.median_survival_time_)

med_minus = median_os(m_a[m_a['BIT_post']==0])
med_plus  = median_os(m_a[m_a['BIT_post']==1])
print(f"\nMedian OS: BIT- = {med_minus:.0f} d, BIT+ = {med_plus:.0f} d")
print(f"  Paper-reported: 309 d, 405 d")

# ============================================================
# SECTION 2: PROPORTIONAL HAZARDS TEST (Fig 5a contrast)
# ============================================================

print("\n" + "="*70)
print("PROPORTIONAL HAZARDS TEST (Fig 5a contrast)")
print("="*70)

# Univariate
ph_uni = proportional_hazard_test(cph, fit, time_transform='rank')
print(f"\nUnivariate Schoenfeld test: stat = {ph_uni.summary.loc['BIT_post','test_statistic']:.2f}, "
      f"p = {ph_uni.summary.loc['BIT_post','p']:.4f}")

# Multivariable
mv = m_a[['Overall_survival_days','Event','BIT_post','Age','Sex_F',
          'Pretreatments','BIT_pre','DC_known']].astype(float)
cph_mv = CoxPHFitter(); cph_mv.fit(mv, 'Overall_survival_days', 'Event')
ph_mv = proportional_hazard_test(cph_mv, mv, time_transform='rank')
print(f"Multivariable Schoenfeld test (BIT_post): "
      f"stat = {ph_mv.summary.loc['BIT_post','test_statistic']:.2f}, "
      f"p = {ph_mv.summary.loc['BIT_post','p']:.4f}")

# ============================================================
# SECTION 3: TIME-WINDOW STRATIFICATION (Fig 5a contrast)
# ============================================================

print("\n" + "="*70)
print("TIME-WINDOW HAZARD RATIO (Fig 5a contrast)")
print("="*70)

for lo, hi, label in [(0, 90, '0-90 d'), (90, 99999, '90+ d')]:
    s = m_a[m_a['Overall_survival_days'] >= lo].copy()
    s['t'] = np.minimum(s['Overall_survival_days'], hi) - lo
    s['e'] = np.where(s['Overall_survival_days'] <= hi, s['Event'], 0)
    s = s[s['t'] > 0]
    f = s[['t','e','BIT_post']].astype(float)
    c = CoxPHFitter(); c.fit(f, 't', 'e')
    rr = c.summary.loc['BIT_post']
    print(f"  {label}: n = {len(f)}, events = {int(s['e'].sum())}, "
          f"HR = {rr['exp(coef)']:.2f} ({rr['exp(coef) lower 95%']:.2f}-"
          f"{rr['exp(coef) upper 95%']:.2f}), p = {rr['p']:.3f}")

# ============================================================
# SECTION 4: ELIGIBILITY-LANDMARK SWEEPS
# ============================================================

print("\n" + "="*70)
print("LANDMARK SENSITIVITY ANALYSES")
print("="*70)

LANDMARKS = [0, 30, 60, 90, 120, 180]

def landmark_sweep(df, covariates, label):
    """At each landmark L, restrict to OS>=L, reset time, re-fit Cox."""
    print(f"\n{label}:")
    print(f"{'LM':<6}{'n':<6}{'HR':<8}{'95% CI':<18}{'p':<10}")
    for lm in LANDMARKS:
        s = df[df['Overall_survival_days'] >= lm].copy()
        s['t'] = s['Overall_survival_days'] - lm
        cox = s[['t','Event'] + covariates].astype(float)
        for c in cox.columns[2:]:
            if cox[c].std() == 0:
                cox = cox.drop(columns=[c])
        c = CoxPHFitter(); c.fit(cox, 't', 'Event')
        r = c.summary.loc['BIT_post']
        ci = f"{r['exp(coef) lower 95%']:.2f}-{r['exp(coef) upper 95%']:.2f}"
        print(f"{lm:<6}{len(s):<6}{r['exp(coef)']:<8.3f}{ci:<18}{r['p']:<10.3f}")

# Fig 5a contrast — unadjusted and adjusted
landmark_sweep(m_a, ['BIT_post'],
               "Fig 5a: BIT+ vs BIT- (full actionable cohort), unadjusted")
landmark_sweep(m_a, ['BIT_post','Age','Sex_F','Pretreatments','BIT_pre','DC_known'],
               "Fig 5a: same, adjusted for age, sex, prior lines, BIT_pre, DC_known")

# Fig 5c subgroup — unadjusted and adjusted
landmark_sweep(sub_5c, ['BIT_post'],
               "Fig 5c subgroup: BIT+ vs BIT-Rx+ (no prior systemic Rx), unadjusted")
landmark_sweep(sub_5c, ['BIT_post','Age','Sex_F'],
               "Fig 5c subgroup: same, adjusted for age and sex")

# Fig 5b contrast — unadjusted and adjusted
landmark_sweep(sub_5b, ['BIT_post'],
               "Fig 5b: BIT+ vs BIT-Rx- (full actionable cohort), unadjusted")
landmark_sweep(sub_5b, ['BIT_post','Age','Sex_F','Pretreatments','BIT_pre','DC_known'],
               "Fig 5b: same, adjusted for age, sex, prior lines, BIT_pre, DC_known")

print("\n" + "="*70)
print("Reproduction complete.")
print("="*70)
