nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow BENCHMARK_COMPARISON_PROBE {
    main:
    reference = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    identical = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    deformed = file("${projectDir}/tests/fixtures/benchmark/model_deformed.pdb", checkIfExists: true)
    malformed = file("${projectDir}/tests/fixtures/benchmark/malformed.cif", checkIfExists: true)

    predictions = channel.of(
        tuple([id: 'identical', model: 'fixture'], identical),
        tuple([id: 'deformed', model: 'fixture'], deformed),
        tuple([id: 'malformed', model: 'fixture'], malformed)
    )
    references = channel.of(
        tuple('identical', reference),
        tuple('deformed', reference),
        tuple('malformed', reference)
    )

    BENCHMARK(predictions, references, null, ['fixture'], false)

    emit:
    scores = BENCHMARK.out.scores
    summary = BENCHMARK.out.summary
    missing_report = BENCHMARK.out.missing_report
}
