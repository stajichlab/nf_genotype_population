// modules/local/reference_index/main.nf
//
// Builds the two index files every GATK and samtools step needs, from the
// reference FASTA itself, on every run:
//   <fasta>.fai   samtools faidx                  (contig names and lengths)
//   <base>.dict   gatk CreateSequenceDictionary   (base = fasta name minus .fa/.fasta/.fna)
//
// Why the pipeline builds these instead of taking them as inputs: an index
// that was made from a different FASTA (or an earlier version of it) causes
// silent interval and contig errors. Building from the FASTA makes the
// indexes match the reference by construction. Both steps take seconds for a
// fungal genome.
//
// GATK looks for the dictionary by replacing the FASTA extension with .dict.
// A file named <fasta>.dict (for example, FungiDB-50_..._Genome.fasta.dict)
// is not found, which stops HaplotypeCaller with "Fasta dict file ... does not
// exist". The base-name rule below avoids that.
//
// The GATK 4.5 image also provides samtools, so one container covers both.

process REFERENCE_INDEX {
    tag "${reference.name}"
    label 'process_low'

    input:
    path reference

    output:
    path "${reference.name}.fai", emit: fai
    path "${reference.name.replaceFirst(/\.(fa|fasta|fna)$/, '')}.dict", emit: dict

    script:
    def base = reference.name.replaceFirst(/\.(fa|fasta|fna)$/, '')
    """
    set -euo pipefail
    samtools faidx "${reference}"
    gatk --java-options "-Xmx4g" CreateSequenceDictionary -R "${reference}" -O "${base}.dict"
    """
}
