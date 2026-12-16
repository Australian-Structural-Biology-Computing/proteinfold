nextflow.enable.dsl = 2

include { BENCHMARK } from '../main'

workflow BENCHMARK_BEHAVIOR_PROBE {
    main:
    reference = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    scenario = params.benchmark_test_case
    strict = false

    if (scenario == 'duplicates') {
        predictions = channel.of(
            tuple([id: 'dup_sample', model: 'esmfold2'], reference),
            tuple([id: 'dup_sample', model: 'esmfold2'], reference)
        )
        references = channel.of(tuple('dup_sample', reference))
        models = ['esmfold2']
    } else if (scenario == 'missing') {
        predictions = channel.empty()
        references = channel.of(tuple('referenced_<sample>&', reference, [msa_type: 'search <A> & B']))
        models = ['esmfold2', 'boltz2']
    } else if (scenario == 'strict') {
        predictions = channel.empty()
        references = channel.of(tuple('referenced_sample', reference))
        models = ['esmfold2']
        strict = 'true' // Also exercise CLI-style Boolean coercion.
    } else if (scenario == 'multi_mode') {
        predictions = channel.of(
            tuple([id: 'multi_sample', model: 'esmfold2'], reference),
            tuple([id: 'multi_sample', model: 'boltz2'], reference),
            tuple([id: 'multi_sample__benchmark_1', model: 'esmfold2'], reference),
            tuple([id: 'multi_sample__benchmark_1', model: 'boltz2'], reference)
        )
        references = channel.of(tuple('multi_sample', reference), tuple('multi_sample__benchmark_1', reference))
        models = ['esmfold2', 'boltz2']
    } else if (scenario == 'multiqc_labels') {
        def results = [
            ['boltz2', 'search/hmmer', 0.2, 1.0],
            ['boltz2', 'search/hmmer', 0.4, 1.0],
            ['esmfold2', 'search/hmmer', 0.1, 1.0],
            ['esmfold2', 'search/hmmer', 0.5, 1.0],
            ['boltz2', 'search%2Fhmmer', 0.1, 1.0],
            ['boltz2', 'run_fastqc.ccs\\set[1]|ReadsPerGeneAligned', 0.05, 1.0],
            ['boltz2', 'search/hmmer', 0.9, 0.6],
            ['boltz2', 'search%2Fhmmer', 0.9, 0.7],
        ]
        predictions = channel.fromList(results.withIndex().collect { row, seed ->
            tuple([
                id: 'tied', model: row[0], msa_type: row[1], benchmark_settings: [random_seed: seed],
                stub_benchmark_result: [tm_score: row[2], reference_coverage: row[3]],
            ], reference)
        })
        references = channel.of(tuple('tied', reference))
        models = ['boltz2', 'esmfold2']
    } else if (scenario == 'no_references') {
        predictions = channel.of(tuple([id: 'plain_sample', model: 'esmfold2'], reference))
        references = channel.empty()
        models = ['esmfold2']
        strict = true
    } else {
        error("Unknown benchmark test case: ${scenario}")
    }

    BENCHMARK(predictions, references, models, strict)

    emit:
    scores         = BENCHMARK.out.scores
    multiqc        = BENCHMARK.out.multiqc
    missing        = BENCHMARK.out.missing
    missing_report = BENCHMARK.out.missing_report
}
