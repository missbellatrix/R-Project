# AI Adoption by College Students from Different Backgrounds

> Mapping the divide: who uses AI, who doesn't, and why it matters.

A reanalysis of an open survey of Indonesian university students, built in **R**. The project corrects the measurement and structural models of the original published analysis, then cross-checks the results with machine learning. Indonesia is the primary dataset; published studies from Vietnam and China are used for a qualitative comparison only.

Developed as part of the **IT Workshop** (November 2026).

## Team

Harshita Uttam, Bhavya, Prerna Kumari, Vijeta Verma, Janhvi Gupta

## Research Question

What factors drive or block students' motivation to keep using AI, and how do those patterns differ across groups?

| RQ | Focus | Question |
|----|-------|----------|
| RQ1 | Measurement | Does the questionnaire measure distinct, reliable constructs? |
| RQ2 | Structural model | Do performance expectations, difficulties and concerns predict attitude, and does attitude predict continued-use motivation? |
| RQ3 | Group differences | Do relationships differ by gender, university type, education level or field of study? |
| RQ4 | Predictive cross-check | Do ML models rank predictors similarly to SEM, or reveal structure it misses? |

## Why a Reanalysis?

The original published analysis of the Indonesian dataset left several issues unresolved:

1. The same correlation matrix appeared under different demographic headings.
2. Demographic codes were treated as outcomes rather than controls/predictors.
3. The five-construct questionnaire structure was never validated.
4. Challenges and perceptions items mixed different meanings.
5. No corrected model or ML cross-check was reported.

## Data

| | |
|---|---|
| **Primary dataset** | Open survey of Indonesian university students (Mendeley Data) |
| **Sample** | 535 students, 152 universities, 20 provinces |
| **Instrument** | 39 rating statements, 4-point agreement scale |
| **Collected** | Online Google Forms survey, August–October 2024 |
| **Constructs** | Performance expectancy, challenges/difficulties, attitude, perceptions/concerns, motivation |
| **Demographics** | Gender, university type, education level, field of study |

- Dataset and survey: https://data.mendeley.com/datasets/b89t4x2c2y/1
- Original research paper: https://www.sciencedirect.com/science/article/pii/S235234092500825X

**Comparison studies (not pooled with the Indonesian sample):**

- Vietnam (59 valid responses; students and lecturers): https://eurokd.com/doi/10.32038/sem.2026.19.04
- China (348 IT/engineering students): https://ieeexplore.ieee.org/abstract/document/10247529

## Conceptual Model

| Code | Construct |
|------|-----------|
| PE | Performance expectancy |
| DIFF | Difficulties |
| ATU | Attitude |
| RISK | Concerns about AI |
| MIUA | Motivation to keep using AI |

Controls: gender, university type, education level. Hypotheses H1–H7 cover the direct paths, H8 covers indirect effects through ATU, and H9 covers demographic controls.

## Methodology

The analysis runs in four phases:

1. **Measurement validation**: CFA, reliability, convergent and discriminant validity
2. **Structural model**: WLSMV SEM, hypothesis tests, mediation, robustness (WLSMV vs. MLR)
3. **Subgroup analysis**: ANOVA with Holm adjustment, measurement invariance, multi-group paths
4. **ML cross-check**: repeated 10-fold CV with linear regression, random forest and boosting, plus SHAP and clustering

**Tools:** R, `lavaan` for SEM; repeated cross-validation and feature-importance methods for ML.

## Key Findings

**Measurement.** The original five-construct model had acceptable fit (CFI = .930, RMSEA = .069). The revised v3 model improved on it (CFI = .944, RMSEA = .066) after removing items CU4, AUP4 and AUP5 based on item wording. The RISK construct remains weakly measured (AVE = .331, CR = .584), so its results are treated as exploratory.

**Structural model** (standardised WLSMV coefficients):

| Path | β | Conclusion |
|------|---|------------|
| PE → ATU | .417 | Supported |
| ATU → MIUA | .541 | Supported |
| PE → MIUA | .189 | Supported |
| DIFF → ATU | −.101 | Not supported |
| DIFF → MIUA | −.004 | Not supported |
| RISK → ATU | .462 | Significant; exploratory |
| RISK → MIUA | .157 | Significant; exploratory |

The model explains 56% of the variance in attitude and 67% in motivation. Attitude partially mediates the effect of performance expectancy (indirect β = .226).

**Subgroups.** Education level is the clearest difference: D3 students scored higher than S1 students on all five constructs. Gender and field of study showed no meaningful differences after adjustment, and measurement invariance held.

**ML cross-check.** Flexible models did not outperform linear regression (best R² ≈ .51). Demographics alone explain very little (R² ≈ .07). SHAP ranks ATU first and PE second, in line with the SEM. Clustering suggests acceptance is a continuum rather than distinct adopter types (best silhouette = 0.262).

**Cross-country context.** Perceived usefulness is consistently relevant across Indonesia, Vietnam and China. Comparisons are qualitative only, since populations, scales and constructs differ.

## Takeaways

1. Attitude matters most for continued-use motivation.
2. Usefulness drives motivation, both directly and through attitude.
3. Demographics add little predictive power.
4. SEM and ML converge on the same leading predictors.

## Limitations

- The revised measurement structure was selected on the same dataset and needs independent validation.
- RISK reliability is low, so related findings are exploratory.
- The survey is online and self-selected (69% female, 89% public university).
- Cross-sectional data support associations, not causal claims.
- D3 and private-university subgroup estimates are less precise because the groups are small.
- No university identifier, institutional-support scale or digital-literacy scale was available.

## Repository Structure

<!-- Update this section to match the actual files in the repo -->

```
R-Project/
├── data/          # survey data (or a link to the Mendeley source)
├── scripts/       # R scripts for CFA, SEM, subgroup analysis and ML
├── outputs/       # tables and figures (e.g. SHAP plot, clustering plot)
└── README.md
```

## Getting Started

### Requirements

- R (4.x recommended)
- RStudio (optional)

### Install packages

```r
install.packages(c(
  "lavaan", "semTools", "psych", "tidyverse",
  "caret", "randomForest", "xgboost", "shapviz",
  "cluster", "mclust", "ggplot2"
))
```

> Adjust this list to match the libraries actually loaded in your scripts.

### Run

```bash
git clone https://github.com/missbellatrix/R-Project.git
cd R-Project
```

Download the dataset from the Mendeley link above into `data/` if it is not already included, then run the scripts in order: measurement validation, structural model, subgroup analysis, ML cross-check.

## Next Steps

- Validate the revised structure on an independent sample.
- Collect comparable cross-country data.
- Complete the cross-country comparison and dashboard/paper development.

## Acknowledgements

Thanks to the authors of the original Indonesian survey for making their data openly available, and to the authors of the Vietnam and China studies used for context.
