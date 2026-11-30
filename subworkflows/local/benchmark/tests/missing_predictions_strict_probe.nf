nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow MISSING_PREDICTIONS_STRICT_PROBE {
    main:
    ch_references = channel.of(
        tuple('referenced_sample', file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true))
    )

    // A CLI-style String exercises the Boolean coercion in the subworkflow.
    BENCHMARK(
        channel.empty(),
        ch_references,
        null,
        ['esmfold'],
        'true'
    )

    emit:
    missing = BENCHMARK.out.missing
}
