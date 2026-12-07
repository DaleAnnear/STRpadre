process NORMALIZE_STRKIT {
    tag "${sample_id}:normalize:strkit"
    label 'normalize'
    container(params.normalizer_container)
    publishDir path: { "${outdir}/normalized/strkit" }, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(platform), path(native_dir), path(manifest)
    val outdir

    output:
    tuple val(sample_id), val(platform), path("${sample_id}.strkit.normalized.tsv.gz"), emit: calls
    path "${sample_id}.strkit.normalize.versions.yml", emit: versions

    script:
    """
    python3 ${projectDir}/bin/normalize_calls.py --caller strkit --sample-id '${sample_id}' --platform '${platform}' \\
      --vcf '${native_dir}/calls.vcf.gz' --locus-manifest '${manifest}' \\
      --source-vcf 'raw/strkit/${sample_id}.strkit.native/calls.vcf.gz' --output '${sample_id}.strkit.normalized.tsv.gz' \\
      --versions '${sample_id}.strkit.normalize.versions.yml'
    """

    stub:
    """
    printf 'sample_id\\tplatform\\tcanonical_locus_id\\tchr\\tcanonical_start\\tcanonical_end\\treference_build\\tmotif\\tcaller\\tcall_status\\tallele1_length_bp\\tallele2_length_bp\\tallele1_copy_number\\tallele2_copy_number\\tallele1_sequence\\tallele2_sequence\\tgenotype_quality\\tread_support_allele1\\tread_support_allele2\\tphase_set\\thaplotype_labels\\tfilter_reasons\\tnative_record_id\\tsource_vcf\\tparser_schema_version\\n' | cat > '${sample_id}.strkit.normalized.tsv.gz'
    printf 'caller: strkit\\nnormalizer: stub\\n' > '${sample_id}.strkit.normalize.versions.yml'
    """
}
