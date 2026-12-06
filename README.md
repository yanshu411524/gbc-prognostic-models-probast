# Development versus external-validation discrimination of prognostic models for resected gallbladder cancer

Data and analysis code for the systematic review and meta-analysis of the
discrimination (C-index / AUC) and methodological quality (PROBAST / PROBAST-AI)
of prognostic models for gallbladder cancer after curative-intent (R0/R1)
resection.

- PROSPERO: CRD420261587938
- Design: PRISMA 2020, CHARMS, TRIPOD-SRMA, PROBAST (+ PROBAST-AI)
- Included: 63 reports, 60 studies, 59 cohorts, 74 model rows, 70 unique models
- Pooled training C-index for overall survival: 0.781 (95% CI 0.756-0.804; 16 models)
- Pooled external-validation C-index: 0.729 (95% CI 0.695-0.760; 4 models, 286 patients)

## Contents

```
code/
  analyze.R            Reproduces pooled discrimination estimates and forest plots
data/
  extraction.csv       Study-level and model-level extraction (CHARMS fields)
  probast.csv          PROBAST / PROBAST-AI ratings per model
  analysis_set.csv     Models eligible for each synthesis pool (with reasons)
  pooled_results.csv   Pooled C-index/AUC estimates (REML + Hartung-Knapp)
outputs/
  forest_*.pdf         Forest plots per pool
  pooled_results.csv   Copy of the pooled estimates written by analyze.R
```

## Reproducing the analysis

Requires R (>= 4.3) and the `metafor` package.

```bash
Rscript code/analyze.R
```

The script reads `data/analysis_set.csv`, logit-transforms the discrimination
estimates, fits a random-effects model (restricted maximum likelihood) with the
Hartung-Knapp-Sidik-Jonkman adjustment, back-transforms to the C-index/AUC scale,
and writes the pooled estimates and forest plots to `outputs/`.

Pools are kept separate by validation status (training, internal, external) and
by outcome (OS, early recurrence); they are never mixed.

## License

Code: MIT. Data: CC BY 4.0 (see LICENSE and CITATION.cff).
