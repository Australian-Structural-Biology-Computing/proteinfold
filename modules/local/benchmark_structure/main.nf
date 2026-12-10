process BENCHMARK_STRUCTURE {
    tag "$meta.id-$meta.model"
    label 'process_single'

    // Stub runs only write synthetic JSON and must not pull the large OpenStructure image.
    container {
        workflow.stubRun
            ? null
            : 'registry.scicore.unibas.ch/schwede/openstructure@sha256:9f2669ffde16c45939fc6e8e6dd4f907697301c081edf3d97d464c034a421d19'
    }

    // This image's uutils date ignores %3N precision, breaking Nextflow's task
    // monitor. Select its bundled GNU date before the container's Bash wrapper
    // starts (the task script itself starts too late to fix the initial timestamp).
    // Its OCI entrypoint is `ost`; Docker and Podman must clear it so Nextflow's
    // generated `/bin/bash -c ...` command is executed by Bash rather than by ost.
    containerOptions {
        def options = ['--env BASH_ENV=.benchmark_bash_env']
        if (workflow.containerEngine in ['docker', 'podman']) options << '--entrypoint=""'
        options.join(' ')
    }
    beforeScript '''
    printf '%s\\n' 'if [ -x /usr/bin/gnudate ]; then date() { /usr/bin/gnudate "$@"; }; export -f date; fi' > .benchmark_bash_env
    '''

    input:
    tuple val(meta), path(model, stageAs: 'model/*'), path(reference, stageAs: 'reference/*')

    output:
    tuple val(meta), path('benchmark.json'), emit: scores
    tuple val("${task.process}"), val('openstructure'), eval("command -v ost >/dev/null && ost --version | sed 's/OpenStructure //' || echo stub"), emit: versions, topic: versions

    script:
    def quoted_model     = "'${model.toString().replace("'", "'\\''")}'"
    def quoted_reference = "'${reference.toString().replace("'", "'\\''")}'"
    def metadata = groovy.json.JsonOutput.toJson(meta.benchmark ?: [:]).getBytes('UTF-8').encodeBase64().toString()
    """
    benchmark_structure.py \\
        --model ${quoted_model} \\
        --reference ${quoted_reference} \\
        --metadata-base64 '${metadata}' \\
        --output benchmark.json
    """

    stub:
    def result = groovy.json.JsonOutput.toJson([
        lddt: 1.0, tm_score: 1.0, execution_status: 'success',
        evaluation_status: 'scored', scoring_scope: 'single_chain',
        reference_residues: 20, model_residues: 20, scored_residues: 20,
        reference_coverage: 1.0, model_coverage: 1.0,
        configuration: meta.benchmark ?: [:]
    ] + (meta.stub_benchmark_result ?: [:]))
    def quoted_result = "'${result.replace("'", "'\\''")}'"
    """
    printf '%s\\n' ${quoted_result} > benchmark.json
    """
}
