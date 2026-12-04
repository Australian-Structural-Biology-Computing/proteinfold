nextflow.enable.dsl = 2

include { BENCHMARK } from '../subworkflows/local/benchmark'

workflow BENCHMARK_REPORTING_PROBE {
    main:
    structure = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    predictions = channel.of(
        tuple([id: 'paired', model: 'openfold3', msa_short: 'mmseqs', benchmark_settings: [random_seed: 0]], structure),
        tuple([id: 'paired', model: 'openfold3', msa_short: 'mmseqs', benchmark_settings: [random_seed: 1]], structure)
    )
    references = channel.of(
        tuple('paired', structure),
        tuple('missing', structure, [msa_type: 'hmmer']),
        tuple('missing-byo', structure, [msa_short: 'byo']),
        tuple('missing-default', structure)
    )
    BENCHMARK(predictions, references, ['openfold3'], false)

    channel.topic('versions')
        .unique()
        .map { process_name, tool_name, version -> "\"${process_name}:${tool_name}\": ${version}" }
        .collectFile(name: 'versions.yml', storeDir: params.outdir, newLine: true, sort: true)

    emit:
    scores = BENCHMARK.out.scores
    summary = BENCHMARK.out.summary
    multiqc = BENCHMARK.out.multiqc
    missing = BENCHMARK.out.missing
}
