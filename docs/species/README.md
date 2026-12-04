# Species notes

The pipeline code is species-neutral. Everything that depends on a species
lives here, or in the run's parameters:

| Item | Where it goes |
|---|---|
| Reference genome, index, dictionary | `--reference`, `--reference_fai`, `--reference_dict` |
| Repeat mask | `--mask_bed` |
| Het-per-Mb ploidy cutoff | `--ploidy_het_per_mb_threshold` (no default; required) |
| SnpEff database | `--snpeff_db_dir`, `--snpeff_genome_name` |
| Named sub-populations | `--population_sets` (default `assets/population_sets.yaml`, empty) |
| Per-species calibration record | a file in this folder |

## Files in this folder

- `rhodotorula_dh4148.md`: calibration and reference details for *Rhodotorula mucilaginosa* DH4148.
- `rhodotorula_dh4148/`: the SnpEff entry and population file used for that species.
- `aspergillus_af293.md`: settings for this project (*Aspergillus fumigatus* Af293).

## Setting up a new species

1. **Reference.** Pick one reference. Make its `.fai` and `.dict` files.
2. **Ploidy cutoff.** Calibrate `--ploidy_het_per_mb_threshold` on strains with known ploidy. Record the calibration here. Use `Phase 1` (`-entry PLOIDY_ONLY`) to get `ploidy_inference_all.csv`, then compare its het-per-Mb values with the known ploidy. Do not reuse another species' cutoff without a check.
3. **Mask.** Build a BED of repeat and low-complexity intervals (RepeatMasker, plus dustmasker and TRF, merged). Confirm its contig names match the reference.
4. **SnpEff database.** Build it (recipe below). Pass its directory and genome name.
5. **Populations.** Leave `assets/population_sets.yaml` as `Populations: {}` unless you need named groups.

## SnpEff database recipe (SnpEff 5.x)

A database directory holds a `snpEff.config` at its root and a `data/<genome>/` subdirectory.

```bash
DB=/path/to/snpeff_db
GENOME=MyGenome                        # no spaces; this is --snpeff_genome_name
mkdir -p $DB/data/$GENOME
cp genes.gff    $DB/data/$GENOME/genes.gff     # GFF3
cp genome.fasta $DB/data/$GENOME/sequences.fa

# Base config from the SnpEff install. The container path is in
# conf/modules.config. A config that already has an entry for your
# genome also works.
cp /path/to/base/snpEff.config $DB/snpEff.config
cat >> $DB/snpEff.config <<'EOF'
MyGenome.genome : Species name strain
	MyGenome.chromosomes : chr1,chr2,chrM
	MyGenome.chrM.codonTable : Mold_Mitochondrial
EOF

snpEff -Xmx8g build -gff3 -v -noCheckCds -noCheckProtein \
    -dataDir $DB/data -c $DB/snpEff.config $GENOME
```

Check the build with one test variant in a CDS before a real run. Use
`snpEff eff -c ... -dataDir ... $GENOME test.vcf`. The output should carry an `ANN=` field.

**Version check.** A database built with one SnpEff version will not load in another. The loader reports a version mismatch. Rebuild with the version the pipeline container uses.
