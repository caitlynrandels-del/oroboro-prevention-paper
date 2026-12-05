# oroboro-prevention-paper

Statistical post-processing used for the prevention-lever manuscript: confidence intervals (Wilson) and Bliss-style interaction tables computed from the outputs of a metastatic-cascade simulation sweep. No new simulations are run here.

> Speculative computational modelling only. No clinical claims.

- `scripts/analysis.py`: reads the simulation sweep tables (baseline, single-lever, fine-tipping, pairs), de-duplicates identical lever settings, and writes the three tables below.
- `analysis/per_cancer_with_CI.csv`: per-cancer elimination and overt-colonisation rates with 95% intervals.
- `analysis/single_lever_with_CI.csv`: single-lever effects with intervals.
- `analysis/bliss_interactions.csv`: pairwise lever interactions.

The script reads raw sweep tables from a local `oroboro-prevention-sim` working folder that is not part of this repository, so the script is included for transparency and the output tables are the results.

## Copyright / License
Copyright (c) 2026 Caitlyn Connor Randels. All rights reserved.

Viewing and interacting with the site at https://ccrandels.com/ is permitted. Copying, modifying, redistributing, or reusing the code, design, data, or concepts (including Oroboro, Orb logic, Unified System, and RMF) without written permission is prohibited.
