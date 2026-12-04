nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow BENCHMARK_BEHAVIOR_PROBE {
    main:
    reference = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    scenario = params.benchmark_test_case
    strict = false

    if (scenario == 'duplicates') {
        predictions = channel.of(
            tuple([id: 'dup_sample', model: 'esmfold'], reference),
            tuple([id: 'dup_sample', model: 'esmfold'], reference)
        )
        references = channel.of(tuple('dup_sample', reference))
        models = ['esmfold']
    } else if (scenario == 'missing') {
        predictions = channel.empty()
        references = channel.of(tuple('referenced_sample', reference))
        models = ['esmfold', 'boltz']
    } else if (scenario == 'strict') {
        predictions = channel.empty()
        references = channel.of(tuple('referenced_sample', reference))
        models = ['esmfold']
        strict = 'true' // Also exercise CLI-style Boolean coercion.
    } else if (scenario == 'multi_mode') {
        predictions = channel.of(
            tuple([id: 'multi_sample', model: 'esmfold'], reference),
            tuple([id: 'multi_sample', model: 'boltz'], reference)
        )
        references = channel.of(tuple('multi_sample', reference))
        models = ['esmfold', 'boltz']
    } else if (scenario == 'no_references') {
        predictions = channel.of(tuple([id: 'plain_sample', model: 'esmfold'], reference))
        references = channel.empty()
        models = ['esmfold']
        strict = true
    } else {
        error("Unknown benchmark test case: ${scenario}")
    }

    BENCHMARK(predictions, references, null, models, strict)

    emit:
    scores         = BENCHMARK.out.scores
    multiqc        = BENCHMARK.out.multiqc
    missing        = BENCHMARK.out.missing
    missing_report = BENCHMARK.out.missing_report
}
