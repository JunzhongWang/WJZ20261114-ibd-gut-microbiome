# Data and code for: Interval matching leaves no detectable within-subject disease effect while between-subject divergence persists in IBD metagenomes

Analysis code, data tables and result files for the manuscript (npj *Biofilms and Microbiomes* submission).

> **Where the archive is.** This repository is the metadata index, not the archive — it carries
> four files, `README.md`, `CITATION.cff`, `NOTICE` and `LICENSE`. The 33.0 MB archive holding
> everything section 1 lists is attached to the [v1.1.2 release](https://github.com/JunzhongWang/WJZ20261114-ibd-gut-microbiome/releases/tag/v1.1.2)
> and deposited on Zenodo ([10.5281/zenodo.24210660](https://doi.org/10.5281/zenodo.24210660)).
> Sections 1 and 4 below describe the archive root; run those commands there, not here.

**Version:** v1.1.2 · **Released:** 2026-12-02
**Supersedes:** v1.1.1 (2026-11-30); v1.1.0 (2026-11-28); v1.0.1 (2026-11-14) · **Concept DOI:** 10.5281/zenodo.24210660 (always resolves to the newest version)
**Code:** Python 3 (standard library; parts of the strain and subject-level analyses additionally use NumPy) + four small R helpers + a GT-Pro cloud runbook · **License:** MIT (code), CC BY 4.0 (derived tables and data matrices)

This version belongs to the resubmission. The estimator changed from band matching (E2) to interval
standardisation (E3), the validation cohort is 12 healthy and 20 IBD subjects rather than 13 and 20, and
`results/ac/` is new. **v1.0.1 remains the authoritative archive for the numbers in the earlier
submission.** What moved, and why, is in `RELEASE_NOTES_v1.1.0.md`.

**v1.1.1 replays the bias simulation with the subject in it.** The false-positive
curve in Fig. 5B was drawn from pairs sampled independently, so its null
dispersion was that of the 5,466 pairs (0.011 on the log scale) rather than of
the 65 subjects who supply them (0.078); a false-positive rate is bias divided
by standard error, so the printed curve was about eight times too steep and put
1.00 where the cohort puts 0.13. `ac_c2_simulate.py` now carries a subject
intercept (`u^2 + sigma^2` equals the marginal variance, `b_sd` equals the SD of
pair means over sqrt 2), `ac_c2_metric.py` runs the three distance measures under
the same clustering, and `ac_c2_e4.py` draws its subject level on the same scale
as its residual. Recomputed: 0.05 / 0.13 / 0.33 / 0.81 at dE = 0 / 0.5 / 1 / 2
for the unmatched estimator, both comparators at or below 0.08, and the
first-four-visit mean no longer protected (0.05 to 0.16). The five `c2_*.csv`
tables and both Fig. 5B files are regenerated; nothing else in `results/` moves.
Thirteen files that post-date the v1.1.0 seal are included as well -- the G2 and G3 scripts and tables behind Supplementary Tables 1 and 2, the per-distance Mann-Whitney table behind the rank tests, and the activity-restricted bootstrap behind 1.04 (0.81-1.32); v1.1.0 could not rebuild either supplementary table from what it shipped. What changed, and what did not, is in `RELEASE_NOTES_v1.1.1.md`.

**v1.1.2 adds the form-free check and repairs two inherited tables.** The manuscript reads R
off fourteen log-spaced bins with no fitted curve (1.06 against 1.08, 0.93 against 0.98, and a
form-free slope of -0.007 +/- 0.023); that analysis was written on 2026-12-02, after the v1.1.1
seal, and is now shipped as `ac_form_free_ibd.py` plus five `form_free_*.csv` tables. Two files
that v1.1.1 should have refreshed -- `c2_measured_anchors.csv` and `c2_params.json` -- were
carried over from v1.1.0 by the whitelist stager and are corrected here. Neither repair moves a
number in the paper. What changed, and what did not, is in `RELEASE_NOTES_v1.1.2.md`.

## 1. What this archive contains

| Path | What it is |
|---|---|
| `pipeline/` | Analysis pipeline for every figure and table in the paper. `ibd_build_cohort.py` builds the matched-interval cohort from the public inputs; `ac_e3_realdata.py` computes R under the three estimators; `ac_subject_level.py`, `ac_within_effect_size.py`, `ac_e3_tau_sensitivity.py` and `ac_e3_ratio_ci.py` produce the subject-level tests, the equivalence bounds, the interval sweep and the paired ratio intervals; `snv*.py` reproduce the strain layer from the GT-Pro aggregation; `ac_form_free_ibd.py` reads R off log-spaced bins with no fitted form; `ac_fig*.py` and `ibd_*fig*.py` draw the figures. `fetch_cmd3_direct.py` / `fetch_pathways.py` / `rda_extract*.R` reproduce the curatedMetagenomicData retrieval chain that produced `data/`. |
| `results/ac/` | **New in v1.1.0.** Every table behind the interval-standardised estimator and the analyses added for the resubmission: `e3_real.csv` (E1/E2/E3 per group), `e3_compare.csv` (case-to-reference ratios with intervals), `e3_robust.csv`, `e3_functional.csv`, `e3_tau_sensitivity.csv` and `e3_tau_slopes.csv` (sweep of the shared interval from 15 to 240 days), `e3_ratio_paired.csv` (taxonomic-to-functional ratio, paired bootstrap), `within_effect_size.csv`, `c1_*.csv` (bias model), `c2_*.csv` (simulation; recomputed in v1.1.1 with the subject in the draw), `a_contrasts.csv` (equivalence tests), `subj_level_*.csv`, `validation_control_*.csv`, `review_w*.csv`, `form_free_*.csv` (the form-free binning check, added in v1.1.2), plus the written reports that go with them. |
| `results/ibd2/` | Results carried over from v1.0.1 and refreshed: cohort tables, R per group and per interval band, functional-layer results, strain-marker results, the SNV layer (`snv*.csv`, documented in `README_snv.md`), flare/medication contrasts, figure sources (`figs/`, `png/`) and per-subject marker presence matrices (`marker/`). |
| `gtpro/` | Runbook for the strain-level (SNV) extension: GT-Pro genotyping of 1,886 metagenomes against the 53-million-variant catalogue (881 species, 20190723 release) on AWS Spot (`gtpro/README.md`, `DEPLOY_aws.md`). Manifest design, filtering, aggregation, self-test harness, cloud scripts (`aws/`) and catalogue metadata. The 32 GB of raw GT-Pro output is **not** redistributed; `results/ibd2/snv*.csv` hold the derived summaries. |
| `data/HMP_2019_ibdmdb/` | **Input data** for the Multi'omics cohort (PRJNA398089, cMD3 reprocessing): `species.csv`/`species.tsv`, `meta.csv`, `pathway.tsv` (HUMAnN 3) and the unstratified pathway extract. |
| `data/HallAB_2017/` | Same files for the validation cohort (PRJNA385949). |
| `data/cache/` | Retrieval caches needed by two scripts: `sample_metadata.csv` (curatedMetagenomicData sample metadata) and `mp_*.rda` (MetaPhlAn marker-presence resources used by `export_marker_presence.R`). |
| `MANIFEST.csv` | Every file with byte size and SHA-256, for integrity checking. |
| `CITATION.cff` | Machine-readable citation metadata. |

No file contains an absolute path from the authoring machine: every script resolves `data/` and
`results/` relative to the directory that contains `pipeline/`. Run everything from the archive root.

## 2. Cohorts

| Cohort | BioProject | Design | Samples | Subjects |
|---|---|---|---|---|
| Multi'omics (IBDMDB) | PRJNA398089 | stool every 1–2 weeks, up to 1 year | 1,627 | 130 (CD / UC / non-IBD) |
| Hall 2017 validation | PRJNA385949 | stool monthly, up to 12 months | 259 | 32 (20 IBD / 12 healthy) |

Abundance and pathway profiles are curatedMetagenomicData v3 reprocessings (bioBakery 3 / MetaPhlAn 3 /
HUMAnN 3) of the public cohorts. Raw reads are not redistributed; they remain under the BioProject
accessions above. The Multi'omics clinical metadata release (`hmp2_metadata_2018-08-20.csv`) is
distributed through https://ibdmdb.org. No material is under embargo.

## 3. What is *not* included

- **Raw GT-Pro output (32 GB)** — per-SNV genotype calls for 1,886 metagenomes. The derived summaries in
  `results/ibd2/snv*.csv` are included; `gtpro/README.md` and `DEPLOY_aws.md` document how to regenerate
  them from the runs of the two BioProjects.
- **curatedMetagenomicData pathway `.rda` caches** — `pipeline/fetch_pathways.py` re-downloads them from
  ExperimentHub; `data/<study>/pathway.tsv` is included, so this step is only needed to rebuild from source.
- **Manuscript typesetting** — the scripts that assemble the .docx, renumber references or place figures
  are not scientific code and are not deposited. The number-level checks that guard the manuscript text
  read the manuscript source, so they are not included either; every number they check reproduces from
  the tables in `results/`.

## 4. Run order

```bash
# ---- stage 1: cohort + core R (minutes) --------------------------------------
python3 pipeline/ibd_build_cohort.py         # -> results/ibd2/cohort_*.csv, abund_*.csv
python3 pipeline/ibd_strata.py               # -> r_by_group.csv, r_pooled.csv  (E2)
python3 pipeline/ibd_secondary.py            # -> diversity.csv, robustness.csv, subject_*.csv

# ---- stage 2: the primary estimator (E1 / E2 / E3) ---------------------------
python3 pipeline/ac_e3_realdata.py --boot 2000   # -> results/ac/e3_real.csv, e3_compare.csv
python3 pipeline/ac_e3_robust.py                 # -> results/ac/e3_robust*.csv
python3 pipeline/ac_subject_level.py             # -> results/ac/subj_level_*.csv
python3 pipeline/ac_within_effect_size.py        # -> results/ac/within_effect_size.csv
python3 pipeline/ac_e3_tau_sensitivity.py        # -> results/ac/e3_tau_sensitivity.csv
python3 pipeline/ac_e3_ratio_ci.py               # -> results/ac/e3_ratio_paired*.csv
python3 pipeline/ac_a_stats.py                   # -> results/ac/a_contrasts.csv (equivalence)

# ---- stage 3: bias model, simulation, sensitivity ----------------------------
python3 pipeline/ac_c1_bias_model.py             # -> results/ac/c1_*.csv
python3 pipeline/ac_c2_simulate.py               # -> results/ac/c2_*.csv
python3 pipeline/ac_sensitivity.py               # -> results/ac/sens_*.csv
python3 pipeline/sens_prism_controls_ibd.py      # -> results/ac/validation_control_definition.csv
python3 pipeline/sens_prism_taxfunc_ibd.py       # -> results/ac/validation_control_taxfunc.csv

# ---- stage 4: functional layer (HUMAnN 3 pathways) ---------------------------
python3 pipeline/ac_e3_functional.py             # -> results/ac/e3_functional*.csv
python3 pipeline/ibd_functional.py --boot 500    # -> functional_*.csv
python3 pipeline/ibd_pathways.py                 # -> pathway_targeted.csv, pathway_variability.csv
python3 pipeline/ac_form_free_ibd.py             # -> results/ac/form_free_*.csv  [needs e3_functional_compare.csv]

# ---- stage 5: strain markers and SNV layer -----------------------------------
python3 pipeline/ibd_strain_markers.py           # -> marker_R*.csv
python3 pipeline/ibd_pairs_analyses.py           # -> subject_tests.csv, turnover_slopes.csv  [numpy]
python3 pipeline/ibd_snv_collect.py              # -> snv*.csv   [reads the GT-Pro aggregation, see gtpro/]
python3 pipeline/snv13_R_subject_weight.py       # strain-level R, subject-equal-weighted
python3 pipeline/snv32_within_ci.py              # within-subject drift ratio with its interval

# ---- stage 6: figures (< 1 min) ----------------------------------------------
python3 pipeline/ibd_figs.py                     # -> figs/fig1_design.svg
python3 pipeline/ac_fig23.py                     # -> figs/fig2_ratio.svg, fig3_pooled.svg
python3 pipeline/ac_fig45.py                     # -> figs/fig4_subject.svg, fig5_robust.svg
python3 pipeline/ac_fig5_bias.py                 # -> figs/fig5_confounding.svg
python3 pipeline/ac_fig6.py                      # -> figs/fig6_function.svg
python3 pipeline/ibd_snv_summary_fig.py          # -> figs/fig7_strain.svg
```

Figure to script: Fig. 1 `ibd_figs.py`; Figs. 2–3 `ac_fig23.py`; Fig. 4 and Supplementary Fig. 1
`ac_fig45.py`; Fig. 5 `ac_fig5_bias.py`; Fig. 6 `ac_fig6.py`; Fig. 7 `ibd_snv_summary_fig.py`.
All eight are shipped as SVG in `results/ibd2/figs/` and as PNG in `results/ibd2/png/`; the PNGs were
rendered from those same SVG sources.

## 5. Files carried over but no longer feeding the paper

- `results/ibd2/r_by_group.csv`, `r_pooled.csv`, `subject_level.csv`, `subject_tests.csv`,
  `robustness.csv` — the v1.0.1 (E2) tables, kept so the earlier release stays reproducible. The paper
  now reports E3 from `results/ac/`.
- `results/ibd2/snv30_*.csv` and `ibd_snv_persistence_fig.py` — the within-subject persistence figure and
  its three-path analysis were withdrawn before submission; the scripts and tables are kept so the
  withdrawal can be checked, and no figure in the paper depends on them.
- `pipeline/ibd_strata.py` — retained as the E2 comparator, not as a primary result.

## 6. Licence

Code: MIT, in `LICENSE`. Derived tables and data matrices (`data/`, `results/`): CC BY 4.0, recorded in
`NOTICE`. If you reuse the tables, please cite the article and this archive.

## 7. Contact

Junzhong Wang, Department of Infectious Diseases, Union Hospital, Tongji Medical College, Huazhong
University of Science and Technology — wangjunzhong@hust.edu.cn · ORCID 0000-0003-1704-7860
