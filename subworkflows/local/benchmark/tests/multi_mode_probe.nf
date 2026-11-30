nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow MULTI_MODE_PROBE {
    main:
    ch_references = channel.of(
        tuple('multi_sample', file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true))
    )
    model = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)

    // Each selected method emits its own top-ranked structure for the same sample, and the single
    // reference must be reused for every method instead of being consumed by the first match.
    BENCHMARK(
        channel.of(
            tuple([id: 'multi_sample', model: 'esmfold'], model),
            tuple([id: 'multi_sample', model: 'boltz'], model)
        ),
        ch_references,
        null,
        ['esmfold', 'boltz'],
        false
    )

    emit:
    scores         = BENCHMARK.out.scores
    missing        = BENCHMARK.out.missing
    missing_report = BENCHMARK.out.missing_report
}
