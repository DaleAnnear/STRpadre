process MEDAKA {
    tag "${sample_id}:medaka"
    label 'medaka'
    container(params.medaka_container)
    publishDir path: { "${outdir}/raw/medaka" }, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(platform), path(alignment), path(alignment_index), val(sex), val(ploidy),
          path(reference), path(reference_fai), path(catalog), path(config), path(validation_gate)
    val outdir

    output:
    tuple val(sample_id), val(platform), path("${sample_id}.medaka.native"), emit: calls

    script:
    """
    python3 ${projectDir}/bin/run_caller.py --caller medaka --sample-id '${sample_id}' --platform '${platform}' \\
      --alignment '${alignment}' --alignment-index '${alignment_index}' --reference '${reference}' \\
      --catalog '${catalog}' --config '${config}' --sex '${sex}' --ploidy '${ploidy}' \\
      --output-dir '${sample_id}.medaka.native'
    """

    stub:
    """
    mkdir -p '${sample_id}.medaka.native'
    printf '##fileformat=VCFv4.3\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t${sample_id}\\n' > '${sample_id}.medaka.native/calls.vcf'
    cat '${sample_id}.medaka.native/calls.vcf' > '${sample_id}.medaka.native/calls.vcf.gz'
    touch '${sample_id}.medaka.native/calls.vcf.gz.tbi'
    printf 'caller: medaka\\nversion: stub\\n' > '${sample_id}.medaka.native/versions.yml'
    """
}
