nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow NO_REFERENCES_PROBE {
    main:
    // The pipeline invokes BENCHMARK unconditionally, so runs without any reference sample must be
    // a no-op: the prediction below declares no reference and must neither be benchmarked nor
    // validated against the benchmarking cardinality checks.
    BENCHMARK(
        channel.of(
            tuple([id: 'plain_sample', model: 'esmfold'], file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true))
        ),
        channel.empty(),
        null,
        ['esmfold'],
        true
    )

    emit:
    scores         = BENCHMARK.out.scores
    missing        = BENCHMARK.out.missing
    missing_report = BENCHMARK.out.missing_report
}
