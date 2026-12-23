# CK001 — PfRON4 Co-immunoprecipitation

Bait: RON4, `Q8IIK5`, part of the rhoptry neck complex. One biological preparation per
condition, each injected twice: DMSO runs 001/002, rapamycin 003/004, untagged NF54
control 005/006. The two runs within a condition are technical replicates, so the
comparisons are descriptive and carry no p-values.

Input: `input/CK001/list_of_identified_proteins.xlsx`, SHA-256
`efba217897061154baadabb97489910ced987d1349e9af1735feb2eff7e573a7`.

## How to reproduce

`notebooks/CK001_RON4.ipynb` is the whole analysis. Open it in Jupyter and run all
cells; everything in `figures/` and `tables/` comes from that run. CK001 needs only
the Python packages, no R and no SAINTexpress.

## What the experiment shows

The pull-down worked. RON4 is the first or second most intense protein group in every
tagged run, with 79 to 82 assigned spectra and 6 to 9% of the run's signal. It is also
present in both NF54 runs, at 5 and 21 spectra, because the parental line is untagged
rather than RON4-free; the gap between the two is 7.2 log2.

Ranked against the untagged line within each condition, the invasion-associated
proteins and the fluorescent-tag entry fill most of both top tens. 1,001 protein groups
could be ranked in DMSO and 995 in RAPA; a further 516 and 421 were quantified in both
injections of their condition but in neither NF54 run, and carry no difference.

Between conditions the comparison is descriptive. 1,311 of 1,802 groups have a
complete-case fold change, the median is −0.177 log2, and RON4 itself is at −0.477, so
somewhat less bait came down under RAPA. Relative to the bait, RON2, RON5, AMA1 and
RON3 all sit between 0.5 and 1 log2 lower, which is no larger than the difference
between the two injections of a single condition.

## Limitations

1. No statistical inference is possible. One preparation per condition means the two
   runs measure instrument and injection reproducibility, not biological variability.
   No p-values, no FDR, no volcano plot.
2. The NF54 runs are the shallowest in the set, with 2,945 and 4,736 assigned spectra
   against 9,855 to 13,657 in the tagged runs, so a difference against NF54 reflects
   measurement depth as well as recovery.
3. NF54 is untagged, not RON4-free, so it is a control for the tag rather than for the
   protein.
4. Nothing is imputed; a missing measurement stays missing and is never drawn as zero.
5. Median equalisation covers the four tagged runs only. It removes a systematic offset
   between runs and does not make the measurements less variable.
6. Recovery relative to the bait is not a binding affinity and is not evidence that a
   complex came apart.
7. The run-similarity matrix does not follow the sample assignment. The two most
   similar runs in the set are 002/004 (SD 0.46) and 001/003 (0.64), which this
   assignment splits across conditions, while the two pairs it calls repeat injections
   sit at 1.31 (DMSO) and 1.20 (RAPA). Repeat injections of one preparation would be
   expected to agree more closely than runs from different conditions. Figure 3 and
   `interactive/07_differential_recovery.html` are where this is visible.

## Outputs

`figures/` holds nine figures as PDF, SVG, EPS and 400 dpi PNG:

```
01_measurement_depth      05b_top10_recovery
02_missing_measurements   06_normalisation
03_run_similarity         07_differential_recovery
04_technical_replicates   08_selected_proteins
05_bait_recovery
```

`tables/` holds the source data behind every figure, including
`qc_ranked_difference_vs_control` with its companion `qc_recovery_no_control` for the
groups that cannot be ranked, `normalisation_offsets`, `normalisation_sensitivity`,
`focus_protein_summary` and `focus_protein_per_run`. The last holds, for the five
invasion-associated proteins, each run's own raw log2 intensity, the within-condition
difference as the second run minus the first, each tagged run's intensity measured from
the bait in that same run, and the mean bait-relative RAPA/DMSO fold change that
figure 8b plots.

`interactive/` holds one page, an interactive copy of figure 07 that switches between
the three ways of splitting the four tagged runs into two pairs. The notebook does not
write it; `scripts/interactive_ma.py` does.

## The SAINTexpress run

SAINTexpress is no longer part of this notebook: with one control purification injected
twice it scored 757 of 1,778 preys below BFDR 0.01, which measures the depth difference
between the runs more than it measures specificity.

`saint/` keeps the three files that run was given and the `list.txt` it returned:
`bait.dat` (IP, bait, T or C), `prey.dat` (prey id, length, gene name) and `inter.dat`
(IP, bait, prey, spectral count), tab-separated without headers, so the run can be
repeated by hand. The notebook that examined that run, and the tables it produced,
are in the git history at commit `b06d6c6`.
