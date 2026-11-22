// Pick one haplotype FASTA out of a Verkko assembly directory.
// verkko --hap-kmers <pat> <mat> trio: haplotype1 = first (paternal) k-mer set, haplotype2 = second (maternal).
process EXTRACT_VERKKO_HAP {
    tag "${sample_id}_${hap}"
    label 'process_low'

    input:
    tuple val(sample_id), val(hap), path(assembly_dir)

    output:
    tuple val(sample_id), val(hap), val('verkko'), path("${sample_id}_${hap}_verkko.fa"), emit: fasta

    script:
    def n = hap.startsWith('hap1') ? 1 : 2
    """
    src=${assembly_dir}/assembly.haplotype${n}.fasta
    if [ ! -s "\$src" ]; then
        echo "ERROR: \$src missing - Verkko did not finish (check verkko.log, 7-consensus)" >&2
        exit 1
    fi
    cp "\$src" ${sample_id}_${hap}_verkko.fa
    """
}
