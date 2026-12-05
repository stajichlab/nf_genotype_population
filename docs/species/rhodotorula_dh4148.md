# Rhodotorula mucilaginosa DH4148

Reference: GCA_058775505.1 (UCR_RmucDH4148_1.0), genome 20.4 Mb.

Parameters used for this species:

- `--snpeff_genome_name RmucDH4148`
- SnpEff entry and build recipe: `rhodotorula_dh4148/snpeff_entry.config`
- A pre-built database was at `/bigdata/stajichlab/shared/lib/snpeff_db/RmucDH4148`. It was not checked against the current container version.
- Population file example: `rhodotorula_dh4148/population_sets.yaml`. It holds an `all` key, which the pipeline ignores.

## Ploidy calibration

Run on all 319 DH4148 strains (2026-10-03).

- Among strains with at least 10 Mb callable, haploids scored at most 453 hets/Mb and diploids at least 1,785.
- One exception: EXF_12768, a haploid with mixed reads, scored 2,295.
- Strains with 0.9-2.8 Mb callable (4-14% of the genome) gave unstable values (655-10,336).
- A strain with 5.2 Mb callable (25%) gave a normal haploid value.
- The cutoff used by this calibration: `--ploidy_het_per_mb_threshold 1000`.

The old ratio, `het_fraction` (balanced hets / variant sites), must not be used to call ploidy. Its denominator is mostly the hom-alt count, so it shrinks for strains close to the reference. In this population it called 114 of 115 near-reference haploids diploid.
