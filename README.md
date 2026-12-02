# cfDNA-Insight

Can cancer-associated cfDNA be distinguished from non-cancer cfDNA using genomic and fragmentomic features, and how much of the measured performance survives proper validation?

Chromosome entropy was higher in cases in 30 of 33 matched case–control pairs. In pair-grouped nested cross-validation, the two-feature aneuploidy baseline had the highest mean AUC (0.865). The full models achieved 0.850 without CNV and 0.849 with fold-fitted CNV.

## Data

[Zenodo 6914806](https://zenodo.org/records/6914806), CC-BY-4.0. The independent validation cohort from Zhou, Zheng, Fu et al., *Genome Medicine* 2022 (CRAG). Fragment coordinates only, which is why it is openly downloadable.

25 breast and 8 liver cancer patients, each with a control matched on age, sex, smoking and alcohol use. hg19, 11.7-45.2M fragments per sample, roughly 1-3x WGS.

Per Supplementary Table 2, each pair's case and control went through the same library-prep and sequencing batch (5 batches, Cabat1-5). Batch is therefore not confounded with label. This is unusual for public cfDNA data and is the main reason this cohort was used.

`data/README.md` has the download procedure and the sample ID mapping. FinaleDB would have supplied a second cohort but its API was returning 500s.

## Results

### Pair-grouped model comparison

All three models used the same inner and outer matched-pair splits on 66 samples (33 pairs). The CNV reference was fitted on training controls inside each fold.

| Model | Mean AUC | Across-repeat range (2.5th–97.5th percentile) |
|---|---:|---:|
| Two-feature aneuploidy baseline | 0.865 | 0.822–0.889 |
| Full without CNV | 0.850 | 0.816–0.889 |
| Full with fold-fitted CNV | 0.849 | 0.814–0.888 |

The added features did not improve mean AUC in this cohort. The ranges summarize sensitivity to repartitioning and are not population confidence intervals. Median imputation skipped any feature with no observed training values in a given fit.

### Earlier exploratory analyses

Nested CV, 5 outer x 4 inner folds, 10 repeats, ridge logistic regression.

The full-model AUC includes CNV features built using a reference fitted on all healthy samples, including held-out controls. The fold-safe CNV-only row rebuilds that reference in each training fold. The two-feature aneuploidy model uses no healthy reference. The earlier nested CV split individual samples, so matched pairs could span folds. Use the pair-grouped table above for the full-model comparison.

| Feature block | Features | AUC | Band |
|---|---:|---:|---|
| End motifs (4-mer, 5' ends) | 256 | 0.899 | 0.881-0.919 |
| Aneuploidy proxies | 2 | 0.866 | 0.822-0.898 |
| All biological | 1193 | 0.849 | 0.814-0.895 |
| CNV arm z-scores, global reference | 44 | 0.835 | 0.786-0.864 |
| CNV arm z-scores, fold-safe reference | 44 | 0.680 | |
| DELFI short/long profile | 530 | 0.625 | 0.524-0.684 |
| Technical covariates (negative control) | 3 | 0.533 | 0.474-0.596 |
| Fragment size summary | 10 | 0.500 | 0.436-0.569 |
| Fragment size histogram | 351 | 0.462 | 0.360-0.523 |

Full model AUC 0.849, permutation p = 0.005 (200 permutations, which is the floor). Sensitivity 0.70 at 95% specificity. Leave-one-cancer-type-out 0.824; trained on breast and tested on liver, 0.969.

An in silico dilution series over all 8 liver pairs puts a limit of detection on the aneuploidy signal: median 0.11 plasma fraction against the donor's own baseline, and essentially undetectable against a population threshold. See below.

The band is the spread across CV repartitions, not a sampling confidence interval. The true interval at n=66 is wider.

### Fragment size

Size summary 0.500, size histogram 0.462, DELFI 0.625. DELFI is unchanged by depth adjustment (0.629), so this is not a coverage artefact.

The per-feature paired test is the clearer statement. Within the 33 matched pairs, every scalar fragment feature splits near evenly (the last two rows are a motif summary and the aneuploidy feature, for contrast):

| Feature | Case higher in | p |
|---|---:|---:|
| size_median | 14/33 | 0.94 |
| size_mean | 17/33 | 0.60 |
| size_iqr | 11/33 | 0.48 |
| frac_below_150 | 13/33 | 0.48 |
| frac_below_120 | 15/33 | 0.74 |
| frac_167_181 | 15/33 | 0.76 |
| short_long_ratio_global | 15/33 | 0.55 |
| periodicity_10bp | 13/33 | 0.27 |
| motif diversity score | 13/33 | 0.37 |
| **an_chr_entropy** | **30/33** | **3e-07** |

This is not "the classifier failed to find a size signal". No size feature differs between a case and its own matched control.

The DELFI short/long ratio (Cristiano et al. 2019) is the standard feature in this area, and the matching here controls age, sex, smoking, alcohol and batch directly rather than adjusting for them. It still returns nothing.

Possible reasons, which these data cannot distinguish:

- 1-3x coverage may be too low for stable per-window short/long ratios
- the cohort is early-stage (9 Stage IA, 9 Stage IIA of 25 breast)
- `delfi_profile` z-scores within sample, which discards the global size shift. That is a choice made here to remove pre-analytical variation (see `docs/methodology.md`) and it may be discarding signal along with it.

### Aneuploidy

`an_chr_entropy` is the normalised Shannon entropy of per-chromosome fragment proportions. It is higher in the case than in the matched control in 30 of 33 pairs (Wilcoxon p = 3e-07). With `an_coverage_cv` it gives AUC 0.866 on two features.

The paired test is the stronger evidence here, and it is stronger than the AUC: a signed test over 33 matched pairs makes no use of the between-sample variance that a small-n AUC is hostage to. Age, sex, smoking, alcohol and batch are all matched within pair, so none of them explain the difference. Neither feature uses a reference panel, so neither can leak across CV folds.

![chromosome entropy, paired](results/figures/paired_an_chr_entropy.png)

Each line is one matched pair. The group distributions overlap almost completely (medians 0.9646 vs 0.9638); the pairing is what separates them.

### End motifs

0.899 in the ablation above. Within the confounder audit, which uses fewer CV
repeats, the same block gives 0.894 raw and **0.593 after residualising on
chromosome entropy**. The before/after pair is what matters; both come from
the same run.

4-mers are read off the reference at fragment termini. Arm-level gains and losses redistribute coverage across sequence contexts with different base composition, which shifts the 4-mer spectrum without any change in nuclease activity. Treat the motif block as a second measurement of copy number, not as an additional modality.

## Limit of detection

Synthetic mixtures of a cancer donor's plasma into their own matched control's
at known ratios, rescored with a model trained on the other 64 donors. All
eight liver pairs, 5M fragments per mixture, 5 replicates per level.

Subsampling to 5M reproduces both features to the sixth decimal against donors
at full depth (45M and 12M), so the mixtures are faithful.

Chromosome entropy is linear in mixing fraction in every pair, R² median 0.999
(min 0.990), with a replicate SD near 5e-05. The feature measures tumour
content precisely, and all eight pairs move in the cohort direction.

What it cannot do is measure it against a threshold set on other people.

| | own-baseline LOD (3 SD) | population threshold |
|---|---:|---|
| median across 8 pairs | **0.108** | not detected |
| best pair (MAL0945) | 0.067 | not detected |
| worst pair (MAL0646) | 0.289 | detected only undiluted |

![LOD across donors](results/figures/lod_panel.png)

Against a population threshold the feature essentially never works: four of
the eight pairs were not flagged at any fraction tested, including undiluted;
three only at 1.0; one at 0.5. Against the donor's own baseline the median
limit is 0.11 plasma fraction.

**The spread between donors is the result worth quoting, not any single
number.** The own-baseline LOD varies 4.3x across pairs, and it tracks the
size of that donor's case-control difference almost exactly, since replicate
precision is near-constant. MAL0646 and MAL0945 are both stage 1a and sit at
opposite ends, so this is not a stage effect. It is how much that particular
tumour shifts the feature.

An earlier version of this README quoted 0.08 from MAL1246 alone. That pair
turns out to be better than typical; the median is 0.11 and the range runs to
0.29. A single-donor LOD is not a cohort estimate, and the first pair here was
chosen for sequencing depth rather than effect size.

Caveats, in order of how much they matter.

**Linearity is weaker evidence than it looks.** Mixing two samples that differ
in any feature produces a linear response in that feature by construction.
R² = 0.999 says the series resolves the mixture cleanly; it does not
independently confirm the feature tracks cancer. The cohort-level paired test
does that.

The second aneuploidy feature makes the point concrete. `an_coverage_cv` is
equally linear and gives lower LODs, but its slope is *negative* in two of the
eight donors while cases exceed controls in 23 of 33 pairs cohort-wide. Those
donors' LODs measure resolution rather than detection.
`03_dilution_lod.py` and `05_dilution_panel.py` compare each slope against the
cohort direction and exclude discordant donors from the pooled figure.

Replicate spread captures sampling noise in the mixture, not extraction,
library prep or batch, so every own-baseline figure here is optimistic for a
real longitudinal assay.

Eight donors is still a small panel, and all of them are liver. The breast
pairs were not run.

## Validation details

**Negative control.** A model trained only on technical covariates (fragment count, log count, median MAPQ, fraction of empty bins) reaches 0.533, p = 0.37. Depth is null within pairs (48% of 33, p = 0.34).

An earlier version of this block also contained chromosome entropy and bin-coverage dispersion, which are copy-number readouts rather than library metrics, and it scored 0.886. They have been moved to the `aneuploidy` block. `tests/test_pipeline.py` asserts that nothing matching `entropy` or `coverage_cv` can reappear in the technical block.

**CNV reference panel.** Fitting the healthy coverage reference across all healthy samples gives 0.835; rebuilding it inside each training fold gives 0.680. At n=16 the same comparison is 0.963 vs 0.786. Each test-fold healthy sample is roughly 1/n of the reference it is scored against. Use `--cnv-fold-safe` to compute both.

**Mediator adjustment.** Residualising on chromosome entropy raises fragment size from 0.489 to 0.713 and size histogram from 0.442 to 0.765. These increases are artefacts: the negative control also rises (0.507 to 0.606), and removing aneuploidy cannot reveal library signal. Aneuploidy is downstream of the label, so partialling it out conditions on a mediator. Decreases in that column are informative, increases are not. `04_confounder_audit.py` checks for this using the negative control.

**Pairing.** Table S2 states that `MAL####m` is the matched control for `MAL####`. `00_check_pairing.py` confirms it from the fragment files: exact coordinate overlap between paired samples matches the unrelated-sample baseline (median ratio 1.0 over 8 liver pairs), so they are different people. The check uses coordinates only, never fragment length.

## Scope

- Starts from fragment coordinates, not FASTQ. No alignment, so alignment parameters cannot be varied here.
- No somatic variant calling. At 1-3x it would not be meaningful, and clonal haematopoiesis would confound it at any depth without a matched buffy coat.
- No tumour fraction estimate. The CNV module produces arm-level z-scores against a healthy panel. It is not ichorCNA.
- One cohort, one protocol. Cross-cohort generalisation is untested and the pipeline refuses to report a number for it. Leave-one-cancer-type-out shares lab, protocol and batches, so it tests transfer across tumour type only.
- The learning curve has not converged (0.861 at n=52, 0.835 at n=66).
- Retrospective case-control. At screening prevalence the 95%-specificity operating point would produce far more false positives than true ones.

`docs/limitations.md` has the rest, with what would fix each.

## Running it

```bash
conda env create -f environment.yml && conda activate cfdna-insight
pip install -e ".[dev,full]"

python scripts/00_smoke_test.py                      # 2 min, no downloads
bash   scripts/00_fetch_data.sh                      # hg19 + ENCODE blacklist
bash   scripts/00_fetch_crag.sh all                  # 14.3 GB
python scripts/00_extract_metadata.py --xlsx <Additional file 1>.xlsx
python scripts/00_build_samplesheet.py
python scripts/00_check_pairing.py --raw data/raw/crag/liver

python scripts/01_extract_features.py --samples config/samples.tsv \
    --outdir results/features --fasta data/ref/hg19.fa --genome hg19
python scripts/02_train_evaluate.py --features results/features \
    --outdir results/full --cnv-fold-safe
python scripts/04_confounder_audit.py --features results/features

# generalisation across tumour type rather than cohort
python scripts/02_train_evaluate.py --features results/features \
    --samples config/samples_by_cancer_type.tsv --grouping cancer-type \
    --outdir results/by_cancer_type --skip-permutation

# limit of detection: one donor pair, then the whole liver panel (~1 h)
python scripts/03_dilution_lod.py --features results/features \
    --cancer MAL1246 --healthy MAL1246m --blocks aneuploidy \
    --genome hg19 --outdir results/dilution
python scripts/05_dilution_panel.py --features results/features \
    --cancer-type liver --genome hg19 --outdir results/dilution_panel
```

The smoke test runs everything on simulated fragment files so a broken environment fails in two minutes instead of three hours into a real run. Its numbers mean nothing; the simulator plants the effect it then finds.

Feature extraction takes about 13 s/sample, so 15 minutes for all 66. The
dilution panel is about 8 minutes per pair; it writes each pair as it finishes
and skips completed ones on a re-run.

## Layout

```
notebooks/           01 cohort and QC, 02 fragmentomics, 03 modelling
                     (committed with outputs, so they render on GitHub)
src/cfdna_insight/   io, bins, fragmentomics, cnv, features, modeling,
                     dilution, plots, simulate
scripts/             00 smoke/fetch/metadata/samplesheet/pairing,
                     01 features, 02 evaluate, 03 dilution,
                     04 confounder audit, 05 dilution panel
config/              config.yaml, samples.tsv, samples_by_cancer_type.tsv
tests/               64 tests, simulated data only, no downloads
docs/                project notes, methodology, biological background,
                     limitations
results/             summary.json, confounder_audit.json,
                     dilution/, dilution_panel/, figures, tables
```

All AUCs above reproduced to three decimals on macOS/arm64 and Linux/x86-64.

### Matched-pair benchmark

After extracting the real cohort's features, run the three-model comparison with:

```bash
python scripts/02_train_evaluate.py --features results/features \
    --outdir results/pair_grouped --pair-grouped-benchmark
```

The feature sample sheet must contain complete case–control pairs identified by
`pair_id`. All three models use identical inner and outer pair splits. The
combined CNV model rebuilds the healthy reference within each training fold.
The table is written to `results/pair_grouped/tables/pair_grouped_benchmark.tsv`.
The AUC bounds describe variation across CV repeats. This mode reports AUCs
without permutation tests or an operating threshold.

## License

Code is MIT. The data is CC-BY-4.0 and should be cited as Zhou, Zheng & Liu (2022) along with the CRAG paper. `data/raw/` is gitignored.

## References

Zhou, Zheng, Fu et al., *Genome Medicine* 2022 (CRAG). Cristiano et al., *Nature* 2019 (DELFI). Snyder et al., *Cell* 2016. Jiang et al., *Cancer Discovery* 2020. Adalsteinsson et al., *Nature Communications* 2017 (ichorCNA).
