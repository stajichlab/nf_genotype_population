# Aspergillus fumigatus Af293 (COH_2026 project)

Inputs, all under `/bigdata/stajichlab/shared/projects/A_fumigatus/COH_2026/`:

| Parameter | Value |
|---|---|
| `--cram_dir` | `cram_dir/`: 30 symlinks to Af293-aligned CRAM 3.0 files in `Population_Genomics/Afumigatus_Global/aln/` |
| `--reference` | `reference/FungiDB-50_AfumigatusAf293_Genome.fasta` (9 contigs: Chr1-Chr8, mito) |
| `--reference_fai` | `reference/FungiDB-50_AfumigatusAf293_Genome.fasta.fai` |
| `--reference_dict` | `reference/FungiDB-50_AfumigatusAf293_Genome.fasta.dict` |
| `--metadata` | `metadata.tsv` (strain, ploidy; ploidy column blank) |
| `--ploidy_overrides` | `ploidy_overrides.csv`: 30 rows, all `haploid` |
| `--mask_bed` | `repeats/FungiDB-50_AfumigatusAf293_Genome.RM.bed` (RepeatMasker, 6,052 intervals) |
| `--snpeff_db_dir` | `snpeff_db/` (built with SnpEff 5.2; the existing `Afumigatus_Global` database is SnpEff 4.3 and does not load) |
| `--snpeff_genome_name` | `AfumigatusAf293_FungiDB_50` |
| `--population_sets` | `assets/population_sets.yaml` (empty) |

## Ploidy

- All 30 strains are set to `haploid` in `ploidy_overrides.csv`. This follows the project owner's statement that all these strains are haploid.
- Phase 1 (`run_phase1/`, Dec 3) called all 30 haploid. Het-per-Mb values ranged from 3.9 to 507.
- That Phase 1 run used `--ploidy_het_per_mb_threshold 1000`. That value came from the *Rhodotorula* calibration. It has not been calibrated for Af293. The Phase 1 calls agree with the owner's statement, but that is not a calibration.

## Gaps

- No calibration set exists for Af293 ploidy.
- The RepeatMasker-only mask does not include dustmasker or TRF intervals. The README recommends those.
- The metadata ploidy column is blank. The crosscheck therefore reports `NO_METADATA` for every strain.
