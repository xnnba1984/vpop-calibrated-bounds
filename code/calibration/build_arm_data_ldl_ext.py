# -*- coding: utf-8 -*-
"""
Build data/pcsk9/arm_data_ldl_ext.csv: arm-level LDL-C percent changes from additional alirocumab trials
(new rows only; the 19 rows of data/pcsk9/arm_data_ldl.csv are not repeated).

Each row in SPEC below names the value by trial NCT number, outcome-measure index, group ID (and class title).
Values (mean, dispersion, number analyzed), measure title, results posting date and phase are read from the
ClinicalTrials.gov records data/pcsk9/ctgov/<NCT>.json, not typed by hand. A standard deviation is converted
to SE = SD/sqrt(n) (two decimals). The first 15 columns match data/pcsk9/arm_data_ldl.csv in name and order;
6 columns are appended. Reads local files only; refuses to overwrite an existing output file.

Run from the archive root:
    python3 -I code/calibration/build_arm_data_ldl_ext.py data/pcsk9/arm_data_ldl_ext.csv
"""
import csv, json, math, os, sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # archive code/ folder
import paths  # noqa: E402
SRC = paths.CTGOV_PCSK9
E7_CSV = os.path.join(paths.DATA_PCSK9, "arm_data_ldl.csv")
EXTRA_COLS = ["analysis", "titration_before", "dataset_role", "population", "measure_title", "control_type"]

# Role in the original model paper (Nolain et al. 2022, Table 1)
MODELING = {"NCT01026597", "NCT01074372", "NCT01161082", "NCT01448317", "NCT01723735",
            "NCT01288443", "NCT01288469", "NCT01266876", "NCT01644474"}
VALIDATION = {"NCT01623115", "NCT01644188", "NCT01812707", "NCT01507831"}


def role(nct):
    return "modeling" if nct in MODELING else ("validation" if nct in VALIDATION else "neither")


# ---------------------------------------------------------------- shared trial notes
MMRM = "LS mean±SE (MMRM, given directly by the registry)"
T12 = "from week 12, up-titrated to 150 mg Q2W if week 8 LDL-C≥70 mg/dL, week 12 value before up-titration (registry arm description)"
STATIN_LMT = "background stable-dose statin (rosuva/simva/atorva)±other lipid-lowering therapy (registry intervention description)"

# ---------------------------------------------------------------- row specifications
# Fields: trial, nct, m (outcome-measure index), g (alirocumab group ID), c (control group ID or None),
#       cls (class title or None), regimen, statin ('1'/'0'/''), week, endpoint, interval, analysis,
#       tb (titration_before), population, control_type, note
SPEC = []


def add(**k):
    SPEC.append(k)


def odyssey_pair(trial, nct, m_itt, m_ot, g, c, regimen, statin, population, control_type, note, week=12, tb=0, interval="Q2W"):
    add(trial=trial, nct=nct, m=m_itt, g=g, c=c, cls=None, regimen=regimen, statin=statin, week=week, endpoint="trough",
        interval=interval, analysis="ITT", tb=tb, population=population, control_type=control_type, note=note)
    add(trial=trial, nct=nct, m=m_ot, g=g, c=c, cls=None, regimen=regimen, statin=statin, week=week, endpoint="trough",
        interval=interval, analysis="on-treatment", tb=tb, population=population, control_type=control_type,
        note=note + "; on-treatment = mITT population, data within 21 days after the last injection")


# ODYSSEY COMBO I
odyssey_pair("COMBO I", "NCT01644175", 2, 3, "OG001", "OG000", "75mg_Q2W_statin", "1",
             "high cardiovascular risk (CHD or CHD risk equivalent), FH status not restricted in the registry; all sites in the US", "placebo",
             f"{MMRM}; {T12}; {STATIN_LMT}")
# ODYSSEY COMBO II
odyssey_pair("COMBO II", "NCT01644188", 2, 3, "OG000", "OG001", "75mg_Q2W_statin", "1",
             "high cardiovascular risk (CHD or CHD risk equivalent); multinational", "ezetimibe_active",
             f"{MMRM}; {T12}; background maximum tolerated dose statin; control: ezetimibe 10 mg (active) plus alirocumab placebo")
# ODYSSEY FH I
odyssey_pair("FH I", "NCT01623115", 2, 3, "OG001", "OG000", "75mg_Q2W_statin", "1",
             "heterozygous FH; multinational", "placebo",
             f"{MMRM}; {T12}; {STATIN_LMT}, inclusion criteria text is brief and does not state verbatim that statin-free patients were excluded")
# ODYSSEY FH II
odyssey_pair("FH II", "NCT01709500", 2, 3, "OG000", "OG001", "75mg_Q2W_statin", "1",
             "heterozygous FH; Europe (Netherlands, UK, Czech Republic, Norway)", "placebo",
             f"{MMRM}; {T12}; inclusion and exclusion criteria require daily atorva/rosuva/simvastatin (maximum tolerated dose)±other lipid-lowering therapy")
# ODYSSEY HIGH FH: 150 mg Q2W fixed throughout
HF = "heterozygous FH, screening LDL-C≥160 mg/dL; multinational"
HFN = f"{MMRM}; 150 mg Q2W fixed throughout (78 weeks), no dose adjustment; {STATIN_LMT}"
odyssey_pair("HIGH FH", "NCT01617655", 2, 3, "OG001", "OG000", "150mg_Q2W_statin", "1", HF, "placebo", HFN)
odyssey_pair("HIGH FH", "NCT01617655", 0, 1, "OG001", "OG000", "150mg_Q2W_statin", "1", HF, "placebo", HFN, week=24)
# ODYSSEY LONG TERM: 150 mg Q2W fixed throughout
LT = "heterozygous FH or hypercholesterolemia with CHD/CHD risk equivalent (mixed, proportions not given in the registry); multinational"
LTN = f"{MMRM}; 150 mg Q2W fixed throughout (78 weeks), no dose adjustment; {STATIN_LMT}"
odyssey_pair("LONG TERM", "NCT01507831", 3, 4, "OG001", "OG000", "150mg_Q2W_statin", "1", LT, "placebo", LTN)
odyssey_pair("LONG TERM", "NCT01507831", 1, 2, "OG001", "OG000", "150mg_Q2W_statin", "1", LT, "placebo", LTN, week=24)
# ODYSSEY OPTIONS I: two background-statin strata
OT12 = "from week 12, up-titrated to 150 mg Q2W if week 8 LDL-C≥70 or ≥100 mg/dL (by cardiovascular risk), week 12 value before up-titration"
odyssey_pair("OPTIONS I-A20", "NCT01730040", 2, 3, "OG002", "OG001", "75mg_Q2W_statin", "1",
             "non-FH or heterozygous FH, high cardiovascular risk; background atorvastatin 20 mg", "ezetimibe_active",
             f"{MMRM}; {OT12}; control: ezetimibe 10 mg+atorvastatin 20 mg (active) in the same stratum; same stratum also has a group with atorvastatin increased to 40 mg")
odyssey_pair("OPTIONS I-A40", "NCT01730040", 2, 3, "OG006", "OG005", "75mg_Q2W_statin", "1",
             "non-FH or heterozygous FH, high cardiovascular risk; background atorvastatin 40 mg", "ezetimibe_active",
             f"{MMRM}; {OT12}; control: ezetimibe 10 mg+atorvastatin 40 mg (active) in the same stratum; same stratum also has an atorvastatin 80 mg group and a switch-to-rosuvastatin 40 mg group")
# ODYSSEY OPTIONS II
odyssey_pair("OPTIONS II-R10", "NCT01730053", 2, 3, "OG002", "OG001", "75mg_Q2W_statin", "1",
             "high cardiovascular risk (FH status not restricted in the registry); background rosuvastatin 10 mg", "ezetimibe_active",
             f"{MMRM}; {OT12}; control: ezetimibe 10 mg+rosuvastatin 10 mg (active) in the same stratum; same stratum also has a group with rosuvastatin increased to 20 mg")
odyssey_pair("OPTIONS II-R20", "NCT01730053", 2, 3, "OG005", "OG004", "75mg_Q2W_statin", "1",
             "high cardiovascular risk (FH status not restricted in the registry); background rosuvastatin 20 mg", "ezetimibe_active",
             f"{MMRM}; {OT12}; control: ezetimibe 10 mg+rosuvastatin 20 mg (active) in the same stratum; same stratum also has a group with rosuvastatin increased to 40 mg")
# ODYSSEY ALTERNATIVE: statin intolerance
odyssey_pair("ALTERNATIVE", "NCT01709513", 2, 3, "OG001", "OG000", "75mg_Q2W_nostatin", "0",
             "statin intolerance; heterozygous FH or non-FH, moderate to very high cardiovascular risk; multinational", "ezetimibe_active",
             f"{MMRM}; {OT12}; alirocumab group took double-dummy placebos for atorvastatin and ezetimibe, no statin (other stable non-statin lipid-lowering therapy allowed); "
             "control: ezetimibe 10 mg (active); there is also an atorvastatin 20 mg rechallenge group, not listed in the registry week 12 outcome")
# ODYSSEY JAPAN
odyssey_pair("JAPAN", "NCT02107898", 2, 3, "OG001", "OG000", "75mg_Q2W_statin", "1",
             "Japan; heterozygous FH or non-FH with high cardiovascular risk", "placebo",
             f"{MMRM}; from week 12, up-titrated to 150 mg Q2W if week 8 LDL-C exceeded the Japan Atherosclerosis Society 2012 guideline threshold (≥100 or ≥120 mg/dL), week 12 value before up-titration; "
             "inclusion criteria require a stable daily statin dose (prava/simva/fluva/atorva/pitava/rosuva)±other lipid-lowering therapy")
# ODYSSEY NIPPON: fixed dose in the 12-week double-blind period, includes a 150 mg Q4W arm
NP = "Japan; heterozygous FH or non-FH; non-statin lipid-lowering therapy only, diet only, or lowest-dose statin (atorvastatin 5 mg)"
NPS = "mixed statin use (atorvastatin 5 mg/ezetimibe, bezafibrate or fenofibrate/diet only), proportions not given in the registry"
NPQ4 = "150 mg Q4W alternated with placebo Q4W to keep the blind (registry does not state whether the week 0 injection was active drug or placebo)"
for (mi, mo, ep, extra) in ((0, 1, "trough", "fixed dose in the 12-week double-blind period, week 12 is the predose trough"),
                            (2, 3, "avg10to12", "average of the week 10 and week 12 measurements with weight 0.5 each (MMRM), not a weekly average over weeks 10–12")):
    odyssey_pair("NIPPON", "NCT02584504", mi, mo, "OG000", "OG002", "150mg_Q4W_mixedstatin", "", NP, "placebo",
                 f"{MMRM}; {extra}; {NPQ4}; {NPS}", interval="Q4W")
    odyssey_pair("NIPPON", "NCT02584504", mi, mo, "OG001", "OG002", "150mg_Q2W_mixedstatin", "", NP, "placebo",
                 f"{MMRM}; {extra}; {NPS}")
for r in SPEC:
    if r["nct"] == "NCT02584504" and r["m"] in (2, 3):
        r["endpoint"] = "avg10to12"
OLTP = ("open-label period observed values: mean±SD (OLT population with week 24 data), SE=SD/√n conversion; all patients on 150 mg Q4W in the open-label period, up-titrated to 150 mg Q2W at week 24 depending on whether week 20 LDL-C"
        " met the Japanese guideline target, week 24 value before up-titration; no control group")
add(trial="NIPPON", nct="NCT02584504", m=15, g="OG000", c=None, cls="Week 24", regimen="150mg_Q4W_mixedstatin", statin="",
    week=24, endpoint="trough", interval="Q4W", analysis="on-treatment", tb=0, population=NP, control_type="none",
    note=f"double-blind 150 mg Q4W group: 150 mg Q4W throughout weeks 0–24 (open-label from week 12); {OLTP}; {NPS}")
add(trial="NIPPON", nct="NCT02584504", m=15, g="OG002", c=None, cls="Week 24", regimen="pbo12w_150mg_Q4W_mixedstatin", statin="",
    week=24, endpoint="trough", interval="Q4W", analysis="on-treatment", tb=0, population=NP, control_type="none",
    note=f"double-blind placebo group: placebo weeks 0–12, 150 mg Q4W from week 12, week 24 corresponds to 12 weeks of Q4W dosing (baseline still at randomization); {OLTP}; {NPS}")
# ODYSSEY KT
odyssey_pair("KT", "NCT02289963", 2, 3, "OG001", "OG000", "75mg_Q2W_statin", "1",
             "Korea, Taiwan; high cardiovascular risk (CHD or CHD risk equivalent)", "placebo",
             f"{MMRM}; {T12}; inclusion and exclusion criteria require daily atorva/rosuva/simvastatin (maximum tolerated dose)±other lipid-lowering therapy")
# ODYSSEY EAST
odyssey_pair("EAST", "NCT02715726", 2, 3, "OG001", "OG000", "75mg_Q2W_statin", "1",
             "China, India, Thailand; high cardiovascular risk (CHD or CHD risk equivalent)", "ezetimibe_active",
             f"{MMRM}; {T12}; inclusion and exclusion criteria require daily atorva/rosuva/simvastatin (maximum tolerated dose), and no other lipid-lowering therapy within 4 weeks; control: ezetimibe 10 mg (active)")
# ODYSSEY DM-INSULIN: type 1 and type 2 reported separately, ITT only
DMI = (f"{MMRM}; {T12}; mostly on statins, exclusion criteria explicitly allow statin-intolerant patients, proportion not given in the registry; only ITT analysis at week 12; "
       "n is the week 12 ITT population (baseline and at least one calculated LDL-C around week 12)")
for (lab, g, c, pop) in (("DM-INSULIN-T1DM", "OG000", "OG001", "insulin-treated type 1 diabetes, high cardiovascular risk; multinational (US and Europe)"),
                         ("DM-INSULIN-T2DM", "OG002", "OG003", "insulin-treated type 2 diabetes, high cardiovascular risk; multinational (US and Europe)")):
    add(trial=lab, nct="NCT02585778", m=4, g=g, c=c, cls=None, regimen="75mg_Q2W_mixedstatin", statin="", week=12,
        endpoint="trough", interval="Q2W", analysis="ITT", tb=0, population=pop, control_type="placebo", note=DMI)
# ODYSSEY DM-DYSLIPIDEMIA: measured LDL-C, open-label, usual-care control
add(trial="DM-DYSLIPIDEMIA", nct="NCT02642159", m=6, g="OG000", c="OG001", cls=None, regimen="75mg_Q2W_statin", statin="1",
    week=12, endpoint="trough", interval="Q2W", analysis="ITT", tb=0,
    population="type 2 diabetes with mixed dyslipidemia (TG 150–500 mg/dL), high cardiovascular risk; multinational", control_type="usual_care_active",
    note=("LS mean±SE (MMRM, data from weeks 8–24); measured LDL-C (β-quantification), not calculated LDL-C; open-label; from week 12, up-titrated to 150 mg Q2W if week 8 non-HDL-C≥100 mg/dL"
          ", week 12 value before up-titration; background maximum tolerated dose statin with no other lipid-lowering therapy (no registry clause allowing statin-free patients found); "
          "control: usual care (ezetimibe, fenofibrate, ω-3 fatty acids, niacin, or no added drug, at investigator discretion); results of the separate 'fenofibrate intended' stratum not used"))
# Japanese phase 2 dose finding DFI12361: fixed dose for 12 weeks, on-treatment (LOCF) only
for (g, reg) in (("OG001", "50mg_Q2W_statin"), ("OG002", "75mg_Q2W_statin"), ("OG003", "150mg_Q2W_statin")):
    add(trial="DFI12361", nct="NCT01812707", m=0, g=g, c="OG000", cls=None, regimen=reg, statin="1", week=12,
        endpoint="trough", interval="Q2W", analysis="on-treatment", tb=0,
        population="Japan; primary hypercholesterolemia; background atorvastatin 5–20 mg", control_type="placebo",
        note="LS mean±SE (ANCOVA, missing week 12 values imputed by LOCF; mITT population, data within 21 days after the last injection); fixed dose throughout the 12 weeks; registry gives only the on-treatment analysis")
# ODYSSEY KIDS: pediatric, open-label, non-randomized sequential dose cohorts, primary endpoint at week 8
KN = ("LS mean±SE (MMRM); open-label, non-randomized, sequential dose cohorts by weight tier, 4–6 patients per arm; fixed dose; mITT population, on-treatment data; "
      "background optimal-dose statin±other lipid-lowering therapy, non-statin lipid-lowering therapy for statin-intolerant patients, proportions not given in the registry; no control group")
KIDS8 = (("OG000", "30mg_Q2W_mixedstatin_wtlt50", "Q2W", "<50 kg", "cohort 1"), ("OG001", "50mg_Q2W_mixedstatin_wtge50", "Q2W", "≥50 kg", "cohort 1"),
         ("OG002", "40mg_Q2W_mixedstatin_wtlt50", "Q2W", "<50 kg", "cohort 2"), ("OG003", "75mg_Q2W_mixedstatin_wtge50", "Q2W", "≥50 kg", "cohort 2"),
         ("OG004", "75mg_Q4W_mixedstatin_wtlt50", "Q4W", "<50 kg", "cohort 3"), ("OG005", "150mg_Q4W_mixedstatin_wtge50", "Q4W", "≥50 kg", "cohort 3"),
         ("OG006", "150mg_Q4W_mixedstatin_wtlt50", "Q4W", "<50 kg", "cohort 4"), ("OG007", "300mg_Q4W_mixedstatin_wtge50", "Q4W", "≥50 kg", "cohort 4"))
for (g, reg, itv, wt, coh) in KIDS8:
    add(trial="KIDS", nct="NCT02890992", m=0, g=g, c=None, cls=None, regimen=reg, statin="", week=8, endpoint="trough",
        interval=itv, analysis="on-treatment", tb=0, population=f"children and adolescents (8–17 years) with heterozygous FH; body weight {wt}",
        control_type="none", note=f"{coh}; primary endpoint of the 8-week dose-finding period (week 8 predose trough); {KN}")
for (g, reg, wt) in (("OG000", "150mg_Q4W_mixedstatin_wtlt50", "<50 kg"), ("OG001", "300mg_Q4W_mixedstatin_wtge50", "≥50 kg")):
    add(trial="KIDS", nct="NCT02890992", m=4, g=g, c=None, cls=None, regimen=reg, statin="", week=12, endpoint="trough",
        interval="Q4W", analysis="on-treatment", tb=0, population=f"children and adolescents (8–17 years) with heterozygous FH; body weight {wt}",
        control_type="none", note=f"cohort 4 (12-week dose-finding period); {KN}")
# Pediatric heterozygous FH phase 3 EFC14643: Q2W and Q4W arms (weight-based dosing), each with placebo
PN = ("LS mean±SE (MMRM); weight-based dosing: low dose for <50 kg, high dose for ≥50 kg, within-arm weight distribution not given in the registry; from week 12, changed to 75 or 150 mg Q2W if week 8 LDL-C≥110 mg/dL"
      ", week 12 value before the adjustment; background optimal-dose statin±other lipid-lowering therapy, non-statin lipid-lowering therapy for statin-intolerant patients, proportions not given; control: placebo at the same interval")
for (an, m, cls) in (("ITT", 1, None), ("on-treatment", 20, "Week 12")):
    add(trial="EFC14643", nct="NCT03510884", m=m, g="OG001", c="OG000", cls=cls, regimen="40or75mg_Q2W_mixedstatin", statin="",
        week=12, endpoint="trough", interval="Q2W", analysis=an, tb=0, population="children and adolescents (8–17 years) with heterozygous FH; multinational",
        control_type="placebo", note=PN + ("" if an == "ITT" else "; on-treatment values identical to ITT"))
    add(trial="EFC14643", nct="NCT03510884", m=m, g="OG003", c="OG002", cls=cls, regimen="150or300mg_Q4W_mixedstatin", statin="",
        week=12, endpoint="trough", interval="Q4W", analysis=an, tb=0, population="children and adolescents (8–17 years) with heterozygous FH; multinational",
        control_type="placebo", note=PN + ("" if an == "ITT" else "; on-treatment values identical to ITT"))
# Adult homozygous FH: ODYSSEY HoFH
odyssey_pair("HoFH", "NCT03156621", 0, 11, "OG001", "OG000", "150mg_Q2W_mixedstatin", "",
             "adults with homozygous FH (excluding patients with null mutations in both LDLR alleles; some patients on apheresis); multinational", "placebo",
             "LS mean±SE; 150 mg Q2W, double-blind, fixed dose for 12 weeks; inclusion requires a stable-dose statin, but patients with documented statin failure or intolerance could enroll, proportion not given in the registry; "
             "ITT and on-treatment values identical")
# Pediatric homozygous FH: EFC14660, single arm
for (an, m) in (("ITT", 0), ("on-treatment", 1)):
    add(trial="EFC14660", nct="NCT03510715", m=m, g="OG000", c=None, cls=None, regimen="75or150mg_Q2W_mixedstatin", statin="",
        week=12, endpoint="trough", interval="Q2W", analysis=an, tb=0,
        population="children and adolescents (8–17 years) with homozygous FH (some patients on apheresis); multinational", control_type="none",
        note=("LS mean±SE (MMRM); single-arm, open-label; by body weight 75 mg (<50 kg) or 150 mg (≥50 kg) Q2W, the two tiers reported pooled; "
              "from week 12, up-titrated only if body weight rose to ≥50 kg; background statin±other lipid-lowering therapy or non-statin lipid-lowering therapy (statin-intolerant patients), proportions not given; ITT and on-treatment values identical"))
# SYDNEY syringe study MSC14864: all patients 300 mg Q4W
add(trial="MSC14864", nct="NCT03415178", m=20, g="OG000", c=None, cls="Week 12", regimen="300mg_Q4W_statin", statin="1",
    week=12, endpoint="trough", interval="Q4W", analysis="on-treatment", tb=0,
    population="heterozygous FH or non-FH with high/very high cardiovascular risk; US; background atorvastatin 20/40 mg or rosuvastatin 10/20 mg", control_type="none",
    note=("mean±SD (single-arm-period mITT population with on-treatment week 12 data), SE=SD/√n conversion; all patients 300 mg Q4W: 1 mL or 2 mL syringe at week 0"
          " (randomized), 2 mL syringe for all from week 4; week 12 is the trough after the 3rd dose; no dose adjustment; no control group"))
# Neurocognitive study R727-CL-1532
add(trial="CL-1532", nct="NCT02957682", m=2, g="OG001", c="OG000", cls="Percent change at Week 12", regimen="75mg_Q2W_mixedstatin",
    statin="", week=12, endpoint="trough", interval="Q2W", analysis="ITT", tb=0,
    population="heterozygous FH or non-FH with high/very high cardiovascular risk; aged 40–85 years; multinational", control_type="placebo",
    note=("LS mean±SE; at week 12, blinded up-titration to 150 mg Q2W if week 8 LDL-C≥50 mg/dL, week 12 value before up-titration (arm description in the registry results section); "
          "mostly on statins, inclusion criteria allow statin-intolerant patients, proportion not given; n is the total ITT population (patients with an actual week 12 value may be slightly fewer)"))
# ODYSSEY J-IVUS
add(trial="J-IVUS", nct="NCT02984982", m=8, g="OG001", c="OG000", cls="Week 12", regimen="75mg_Q2W_statin", statin="1",
    week=12, endpoint="trough", interval="Q2W", analysis="ITT", tb=0,
    population="Japan; patients hospitalized for acute coronary syndrome (onset within 4 weeks before randomization)", control_type="standard_care_active",
    note=("LS mean±SE (MMRM, all available data from weeks 4–36, regardless of treatment status); registry calls it the mITT population (baseline and at least one post-baseline value), same definition as the ITT population of the other ODYSSEY trials; "
          "open-label; 75 mg Q2W, up-titrated at week 14 if week 12 LDL-C≥100 mg/dL, week 12 value before up-titration; background atorvastatin ≥10 mg or rosuvastatin ≥5 mg; "
          "randomization stratified by 'on a statin at onset', statin recently started in some patients; control: standard of care (statin dose adjustable, non-statin lipid-lowering therapy could be added)"))
# R727-CL-1032: open-label extension of CL-1003, only patients on placebo in the parent study
add(trial="CL-1032", nct="NCT01576484", m=2, g="OG000", c=None, cls=None, regimen="150mg_Q2W_statin", statin="1",
    week=12, endpoint="trough", interval="Q2W", analysis="on-treatment", tb=0,
    population="heterozygous FH (open-label extension of CL-1003)", control_type="none",
    note=("only patients on placebo in the parent study (alirocumab-naive); 150 mg Q2W open-label; baseline is the extension-study baseline; mean±SD (evaluable patients in the safety population, "
          "data within 21 days after the last injection), SE=SD/√n conversion; inclusion requires a stable daily statin; same patients as in the modeling dataset CL-1003 (NCT01266876); no control group"))


# ---------------------------------------------------------------- read values
def load(nct):
    return json.load(open(os.path.join(SRC, nct + ".json"), encoding="utf-8"))


def cell(meas, gid, cls_title):
    classes = meas.get("classes", [])
    if cls_title is None:
        assert len(classes) == 1, (meas["title"], "class title required")
        cl = classes[0]
    else:
        cands = [c for c in classes if c.get("title") == cls_title]
        assert len(cands) == 1, (meas["title"], cls_title)
        cl = cands[0]
    n = None
    for dn in cl.get("denoms", []):
        for c in dn.get("counts", []):
            if c["groupId"] == gid:
                n = c.get("value")
    if n is None:
        for dn in meas.get("denoms", []):
            for c in dn.get("counts", []):
                if c["groupId"] == gid:
                    n = c.get("value")
    vals = [x for cat in cl.get("categories", []) for x in cat.get("measurements", []) if x["groupId"] == gid]
    assert len(vals) == 1, (meas["title"], gid, cls_title)
    x = vals[0]
    disp = (meas.get("dispersionType") or "")
    if disp == "Standard Error":
        se = x.get("spread")
    elif disp == "Standard Deviation":
        se = f"{float(x['spread']) / math.sqrt(int(n)):.2f}"
    else:
        raise ValueError(f"unhandled dispersion type {disp}: {meas['title']}")
    return x.get("value"), se, n, x.get("spread"), disp


def main():
    out = sys.argv[1]
    if os.path.exists(out):
        sys.exit(f"output file exists, not overwriting: {out}")
    base_cols = next(csv.reader(open(E7_CSV, encoding="utf-8")))
    e7_rows = list(csv.DictReader(open(E7_CSV, encoding="utf-8")))
    e7_keys = {(r["nct"], r["regimen"], r["week"], r["endpoint"]) for r in e7_rows}
    cols = base_cols + EXTRA_COLS
    rows = []
    for s in SPEC:
        d = load(s["nct"])
        om = d["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        meas = om[s["m"]]
        v, se, n, raw_spread, disp = cell(meas, s["g"], s["cls"])
        pv = pse = ""
        if s["c"]:
            pv, pse, _, _, _ = cell(meas, s["c"], s["cls"])
        st = d["protocolSection"]["statusModule"]
        phases = d["protocolSection"]["designModule"].get("phases") or []
        phase = "/".join(p.replace("PHASE", "") for p in phases)
        key = (s["nct"], s["regimen"], str(s["week"]), s["endpoint"])
        assert key not in e7_keys, ("duplicates an existing row", key)
        note = s["note"]
        if disp == "Standard Deviation":
            note = f"{note} (SD={raw_spread}, n={n})"
        rows.append({
            "trial": s["trial"], "nct": s["nct"], "phase": phase, "regimen": s["regimen"], "statin": s["statin"],
            "week": str(s["week"]), "endpoint": s["endpoint"], "pct_change": v, "se": se, "n": n,
            "placebo_pct": pv, "placebo_se": pse, "interval": s["interval"],
            "results_posted": (st.get("resultsFirstPostDateStruct") or {}).get("date"), "note": note,
            "analysis": s["analysis"], "titration_before": str(s["tb"]), "dataset_role": role(s["nct"]),
            "population": s["population"], "measure_title": meas["title"], "control_type": s["control_type"]})
    labels = [(r["trial"], r["regimen"], r["week"], r["endpoint"], r["analysis"]) for r in rows]
    assert len(labels) == len(set(labels)), "duplicate row labels"
    with open(out, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} rows -> {out}")
    for r in rows:
        print(f"{r['trial']:16s} {r['regimen']:30s} wk{r['week']:>2s} {r['endpoint']:9s} {r['analysis']:12s} "
              f"{r['pct_change']:>8s} ± {r['se']:<5s} n={r['n']:<5s} ctrl {r['placebo_pct'] or '-':>6s} ± {r['placebo_se'] or '-':<4s} {r['dataset_role']}")


if __name__ == "__main__":
    main()
