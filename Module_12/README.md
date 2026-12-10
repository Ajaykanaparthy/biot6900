# Module 12 – Clinical Trial Design and Feasibility

**Name:** Ajay Kanaparthy  
**Course:** BIOT 6900 – AI-Powered Biotech Workflows  
**Disease:** Lung Adenocarcinoma (LUAD)

## Objective

Design a biomarker-stratified clinical trial using the three-gene signature (SCN7A, MASP1, and COL6A6) identified through previous portfolio deliverables.

## Data Sources

- TCGA-LUAD PanCancer Atlas (cBioPortal)
- ClinicalTrials.gov API v2

## Completed Analysis

- Part A: Population and molecular signature
- Part B: Kaplan-Meier survival analysis and log-rank test
- Part C: Clinical trial design
- Part D: Power and sample-size calculation
- Part E: Clinical trial landscape and feasibility
- Part F: Poisson-gamma enrollment simulation
- Threshold, power, and recruitment sensitivity analyses

## Key Results

| Parameter | Result |
|---|---|
| Patient cohort | 501 |
| Death events | 181 |
| Log-rank p-value | 0.002096 |
| Trial design | Biomarker-stratified randomized trial |
| Primary endpoint | Overall survival |
| Target hazard ratio | 0.70 |
| Required events | 247 |
| Target enrollment | 772 patients |
| Clinical trial records | 600 |
| Recruiting studies | 123 |
| Minimum simulated sites | 38 |
| Recommended sites | 40 |
| Median enrollment time with 40 sites | 19.32 months |
| 95th-percentile enrollment time | 22.32 months |

## Execution Notes and Limitations

All six computational sections were completed. Treatment interaction analysis could not be performed because the cohort lacked a suitable treatment assignment variable.

The molecular signature is exploratory and has not been independently validated. Survival and registry data are real, while power and enrollment simulations are based on hypothetical trial planning assumptions.

ClinicalTrials.gov retrieval was capped at 600 records.

## Deliverables

- Completed Jupyter notebook
- Four-page clinical trial design report
- README.md
