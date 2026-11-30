nextflow.enable.dsl = 2

include { BENCHMARK } from '../subworkflows/local/benchmark'

workflow BENCHMARK_REPORTING_PROBE {
    main:
    structure = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    predictions = channel.of(
        tuple([id: 'paired', model: 'esmfold', benchmark_settings: [random_seed: 0]], structure),
        tuple([id: 'paired', model: 'esmfold', benchmark_settings: [random_seed: 1]], structure)
    )
    references = channel.of(
        tuple('paired', structure),
        tuple('missing', structure, [msa_type: 'hmmer'])
    )
    BENCHMARK(predictions, references, null, ['esmfold'], false)

    emit:
    scores = BENCHMARK.out.scores
    summary = BENCHMARK.out.summary
    missing = BENCHMARK.out.missing
}
