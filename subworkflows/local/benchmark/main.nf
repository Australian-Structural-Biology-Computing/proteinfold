//
// Reference-structure benchmarking for the top-ranked predicted structures
//

include { BENCHMARK_STRUCTURE } from '../../../modules/local/benchmark_structure'

def publishBenchmarkReport(report) {
    def outdir = file("${params.outdir}/benchmark").createDirIfNotExists()
    report.copyTo(outdir.resolve(report.name))
}

workflow BENCHMARK {

    take:
    ch_predictions           // channel: [val(meta), path(structure)] of the top-ranked predicted models
    ch_references            // channel: [val(id), path(reference), val(reporting_meta)?] of the reference structures
    benchmark_models         // val: normalized method names expected to emit predictions
    benchmark_strict         // val: abort the run when a referenced sample/method produces no benchmark

    main:
    // The pipeline config supplies a Boolean, but callers and tests may pass a CLI-style String, so
    // coerce an omitted or null value to false.
    def strict_benchmark = benchmark_strict instanceof Boolean
        ? benchmark_strict
        : Boolean.parseBoolean(benchmark_strict?.toString() ?: 'false')

    ch_reference_records = ch_references.map { row -> tuple(row[0], row[1], row.size() > 2 ? row[2] : [:]) }
    ch_reference_metadata = ch_reference_records.map { id, _reference, sample_meta -> tuple(id, sample_meta) }

    ch_referenced_predictions = ch_predictions
        .map { meta, structure -> tuple(meta.id, meta, structure) }
        .combine(ch_reference_records, by: 0)
        .map { _id, meta, structure, reference, sample_meta ->
            def benchmark_meta = meta.clone()
            if (sample_meta.msa_type) benchmark_meta.msa_type = sample_meta.msa_type
            benchmark_meta.benchmark = BenchmarkMetadata.describe(benchmark_meta, params)
            tuple(benchmark_meta, structure, reference)
        }

    // Reject duplicate predictions before they can overwrite the same report.
    ch_grouped_predictions = ch_referenced_predictions
        .map { meta, structure, reference -> tuple([meta.id, meta.model, meta.benchmark.configuration_id], meta, [structure], [reference]) }
        .groupTuple()
        .map { key, metas, structures, references ->
            def first_meta = metas[0]
            if (metas.any { it != first_meta }) {
                error("Benchmarking received conflicting metadata for the same sample and method: ${key}")
            }
            def files = structures.flatten()
            if (files.size() != 1) {
                error("Benchmarking requires one predicted structure per sample and method: ${key[0]}, ${key[1]}")
            }
            tuple(first_meta, files[0], references[0])
        }

    BENCHMARK_STRUCTURE(ch_grouped_predictions)

    ch_completed_rows = BENCHMARK_STRUCTURE.out.scores
        .map { meta, score ->
            def result = new groovy.json.JsonSlurper().parse(score.toFile())
            [sample: meta.id, mode: meta.model, run_id: workflow.sessionId.toString()] + meta.benchmark + result
        }

    ch_expected_benchmark_pairs = ch_reference_records
        .combine(channel.fromList(benchmark_models.unique()))
        .map { id, _reference, _sample_meta, model ->
            tuple([id, model], id, model)
        }
        .unique()

    ch_observed_benchmark_pairs = ch_grouped_predictions
        .map { meta, _structure, _reference ->
            tuple([meta.id, meta.model], true)
        }
        .unique()

    ch_missing_benchmark_pairs = ch_expected_benchmark_pairs
        // Unmatched expected pairs are released only after both channels close.
        .join(ch_observed_benchmark_pairs, by: 0, remainder: true)
        .filter { row ->
            row.size() == 4 && row[1] != null && row[3] == null
        }
        .map { _pair, id, model, _observed ->
            tuple(id, model)
        }

    // No output alone does not establish that inference crashed. Preserve that uncertainty.
    ch_missing_rows = ch_missing_benchmark_pairs.combine(ch_reference_metadata, by: 0).map { id, model, sample_meta ->
        [sample: id, mode: model, run_id: workflow.sessionId.toString(),
         execution_status: 'unknown', evaluation_status: 'not_evaluated',
         failure_reason: 'no_top_ranked_prediction', scoring_scope: 'single_chain'] +
            BenchmarkMetadata.describe(sample_meta + [id: id, model: model], params)
    }
    def columns = ['sample', 'mode', 'run_id', 'method_id', 'configuration_id', 'weights_id',
        'msa_type', 'seed', 'selection_rule', 'execution_status', 'evaluation_status',
        'failure_reason', 'scoring_scope', 'reference_residues', 'model_residues',
        'scored_residues', 'reference_coverage', 'model_coverage', 'lddt', 'tm_score',
        'mask_policy', 'reference_sha256', 'model_sha256', 'mask_sha256', 'ost_version', 'settings_json']
    ch_benchmark_rows = ch_completed_rows.mix(ch_missing_rows)
        .collect(flat: false)
        .filter { rows -> rows }
        .map { rows ->
            rows.sort { a, b ->
                (a.sample.toString() <=> b.sample.toString()) ?:
                (a.mode.toString() <=> b.mode.toString()) ?:
                (a.configuration_id.toString() <=> b.configuration_id.toString())
            }
        }

    ch_summary = ch_benchmark_rows
        .map { rows ->
            ([columns.join(',')] + rows.collect { row ->
                columns.collect { column -> BenchmarkMetadata.csvCell(column == 'settings_json' ? groovy.json.JsonOutput.toJson(row.settings) : row[column]) }.join(',')
            }).join('\n') + '\n'
        }
        .collectFile(name: 'benchmark_summary.csv', newLine: false)
        .map { report -> publishBenchmarkReport(report) }

    // Present the useful subset of the benchmark matrix in MultiQC. Keep the full configuration
    // ID in the row key so repeated samples, modes, and seeds cannot overwrite one another.
    ch_multiqc = ch_benchmark_rows
        .map { rows ->
            def data = rows.collectEntries { row ->
                def key = "${row.sample} | ${row.mode} | ${row.configuration_id}"
                [(key): [
                    sample: row.sample,
                    mode: row.mode,
                    weights_id: row.weights_id,
                    msa_type: row.msa_type,
                    seed: row.seed,
                    execution_status: row.execution_status,
                    evaluation_status: row.evaluation_status,
                    failure_reason: row.failure_reason,
                    scored_residues: row.scored_residues,
                    reference_coverage: row.reference_coverage,
                    model_coverage: row.model_coverage,
                    lddt: row.lddt,
                    tm_score: row.tm_score,
                    configuration_id: row.configuration_id,
                ]]
            }
            def content = [
                id: 'proteinfold_benchmark',
                section_name: 'Reference structure benchmarking',
                description: 'Top-ranked predictions compared with samplesheet reference structures. Missing or unsupported comparisons retain their status and have blank scores.',
                plot_type: 'table',
                pconfig: [id: 'proteinfold_benchmark_table', title: 'Reference structure benchmark scores'],
                headers: [
                    sample: [title: 'Sample', description: 'Samplesheet identifier'],
                    mode: [title: 'Mode', description: 'Prediction method'],
                    weights_id: [title: 'Weights', description: 'Declared model weights identifier'],
                    msa_type: [title: 'MSA', description: 'Declared MSA strategy'],
                    seed: [title: 'Seed', description: 'Prediction random seed'],
                    execution_status: [title: 'Execution', description: 'Whether a prediction reached evaluation'],
                    evaluation_status: [title: 'Evaluation', description: 'Structure comparison outcome'],
                    failure_reason: [title: 'Failure reason', description: 'Reason that scores are unavailable'],
                    scored_residues: [title: 'Scored residues', description: 'Aligned residues with resolved CA coordinates', format: '{:,.0f}'],
                    reference_coverage: [title: 'Reference coverage', description: 'Fraction of reference residues scored', min: 0, max: 1, format: '{:,.3f}'],
                    model_coverage: [title: 'Model coverage', description: 'Fraction of model residues scored', min: 0, max: 1, format: '{:,.3f}'],
                    lddt: [title: 'lDDT', description: 'Local Distance Difference Test score', min: 0, max: 1, format: '{:,.3f}', scale: 'Blues'],
                    tm_score: [title: 'TM-score', description: 'Template Modelling score', min: 0, max: 1, format: '{:,.3f}', scale: 'Greens'],
                    configuration_id: [title: 'Configuration ID', description: 'Hash of method settings', hidden: true],
                ],
                data: data,
            ]
            groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(content)) + '\n'
        }
        .collectFile(name: 'proteinfold_benchmark_mqc.json', newLine: false)

    if (!strict_benchmark) {
        ch_missing_benchmark_pairs.subscribe { id, model ->
            log.warn("Benchmark skipped: sample '${id}', method '${model}' produced no top-ranked structure.")
        }
    }

    ch_missing_report = ch_missing_benchmark_pairs
        .map { id, model -> "${id}\t${model}" }
        .collect()
        .filter { rows -> rows }
        .map { rows -> ([ 'sample\tmethod' ] + rows).join('\n') + '\n' }
        .collectFile(name: 'benchmark_missing.tsv', newLine: false)
        .map { report -> publishBenchmarkReport(report) }

    if (strict_benchmark) {
        // collect() releases a single emission once all missing pairs are known, so the run aborts
        // deterministically with the complete gap list instead of racing per-pair errors.
        ch_missing_benchmark_pairs
            .map { id, model -> "${id}\t${model}" }
            .collect()
            .subscribe { rows ->
                if (rows) {
                    error(
                        'Strict benchmarking enabled: no top-ranked structure for the following referenced sample and method pairs: ' +
                        "${rows.join(', ')}. Set --benchmark_strict false to treat missing benchmarks as warnings."
                    )
                }
            }
    }

    emit:
    scores         = BENCHMARK_STRUCTURE.out.scores
    summary        = ch_summary
    multiqc        = ch_multiqc
    missing        = ch_missing_benchmark_pairs
    missing_report = ch_missing_report
}
