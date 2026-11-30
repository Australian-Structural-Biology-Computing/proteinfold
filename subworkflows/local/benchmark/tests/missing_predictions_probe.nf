nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow MISSING_PREDICTIONS_PROBE {
    main:
    ch_references = channel.of(
        tuple('referenced_sample', file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true))
    )

    BENCHMARK(
        channel.empty(),
        ch_references,
        null,
        ['esmfold', 'boltz'],
        false
    )

    emit:
    missing = BENCHMARK.out.missing
    missing_report = BENCHMARK.out.missing_report
}
