nextflow.enable.dsl = 2

include { BENCHMARK } from '../subworkflows/local/benchmark'

workflow BENCHMARK_REPORTING_PROBE {
    main:
    structure = file("${projectDir}/tests/fixtures/benchmark/reference.pdb", checkIfExists: true)
    def seedResults = [
        [tm_score: 0.2, lddt: 0.45, reference_coverage: 0.9, model_coverage: 0.9, scored_residues: 18],
        [tm_score: 0.4, lddt: 0.60, reference_coverage: 0.9, model_coverage: 0.9, scored_residues: 18],
        [tm_score: 0.6, lddt: 0.80, reference_coverage: 0.9, model_coverage: 0.9, scored_residues: 18],
        [tm_score: 0.8, lddt: 0.95, reference_coverage: 0.9, model_coverage: 0.9, scored_residues: 18],
        // This seed is scored but excluded from comparisons by the 0.8 reference-coverage threshold.
        [tm_score: 0.99, lddt: 0.99, reference_coverage: 0.7, model_coverage: 0.7, scored_residues: 14],
    ]
    predictions = channel.fromList(seedResults.withIndex().collect { result, seed ->
        tuple([id: 'paired', model: 'openfold3', msa_short: 'mmseqs', benchmark_settings: [random_seed: seed], stub_benchmark_result: result], structure)
    })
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
