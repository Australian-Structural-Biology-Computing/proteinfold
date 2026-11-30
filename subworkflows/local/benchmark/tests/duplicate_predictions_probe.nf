nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow DUPLICATE_PREDICTIONS_PROBE {
    main:
    ch_references = channel.of(
        tuple('dup_sample', file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true))
    )
    model = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)

    // Repeated emissions for the same sample and method would launch colliding BENCHMARK_STRUCTURE
    // tasks writing the same published JSON path, so the subworkflow must reject them.
    BENCHMARK(
        channel.of(
            tuple([id: 'dup_sample', model: 'esmfold'], model),
            tuple([id: 'dup_sample', model: 'esmfold'], model)
        ),
        ch_references,
        null,
        ['esmfold'],
        false
    )

    emit:
    missing = BENCHMARK.out.missing
}
