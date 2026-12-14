process COLABFOLD_MSA_SERVER {
    tag "$meta.id"
    label 'process_single'
    container 'ghcr.io/tlitfin/proteinfold_colabfold:af3-preview-38683c2'

    input:
    tuple val(meta), path(query, stageAs: 'msa_in/*')
    val model_type
    path(ccd, stageAs: 'components.cif')

    output:
    tuple val(meta), path('raw/*.pickle', arity: '1'), emit: cache

    script:
    def args = task.ext.args ?: ''
    """
    export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
    if [[ '${model_type}' == alphafold3 ]]; then
        test -s components.cif
        export LIBCIFPP_DATA_DIR="\$PWD"
    fi
    colabfold_batch --msa-only --model-type ${model_type} --skip-output plots,msa $args msa_in/ raw/
    """

    stub:
    """
    mkdir raw
    touch raw/msa.pickle
    """
}
