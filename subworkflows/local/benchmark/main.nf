//
// Reference-structure benchmarking for the top-ranked predicted structures
//

include { BENCHMARK_STRUCTURE } from '../../../modules/local/benchmark_structure'

def publishBenchmarkReport(report) {
    def outdir = file("${params.outdir}/benchmark").createDirIfNotExists()
    report.copyTo(outdir.resolve(report.name))
}

def isValidBenchmarkResult(row) {
    row.evaluation_status == 'scored' &&
        row.reference_coverage instanceof Number && row.reference_coverage >= 0.8 &&
        row.tm_score instanceof Number && row.lddt instanceof Number
}

def benchmarkStats(values) {
    def sorted = values.collect { value -> new BigDecimal(value.toString()) }.sort()
    def middle = sorted.size().intdiv(2)
    def median = sorted.size() % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2
    [median: median, mean: sorted.sum() / sorted.size(), min: sorted.first(), max: sorted.last()]
}

def benchmarkMultiqcLabel(value) {
    value.toString()
        .replace('%', '%25').replace('/', '%2F').replace('\\', '%5C')
        .replace('.', '%2E').replace('_', '%5F').replace(':', '%3A')
        .replace('|', '%7C').replace('[', '%5B').replace(']', '%5D')
        .replace('&', '%26').replace('<', '%3C').replace('>', '%3E').replace('"', '%22').replace("'", '%27')
        .replace('ReadsPerGene', '%52eadsPerGene').replace('Aligned', '%41ligned').replace('ccs', '%63cs')
        .replaceFirst(/^-/, '%2D')
}

def benchmarkHtmlEscape(value) {
    value?.toString()?.replace('&', '&amp;')?.replace('<', '&lt;')?.replace('>', '&gt;')?.replace('"', '&quot;')?.replace("'", '&#39;') ?: '—'
}

def benchmarkHtmlNumber(value) {
    value instanceof Number ? String.format(java.util.Locale.ROOT, '%.3f', value as double) : '—'
}

def benchmarkHtmlScore(value, metric) {
    if (!(value instanceof Number)) return '—'
    def score = value as double
    def colour = metric == 'tm'
        ? (score < 0.3 ? '#d73027' : score < 0.5 ? '#fdae61' : '#1a9850')
        : (score < 0.5 ? '#f0743e' : score < 0.7 ? '#f9d613' : score < 0.9 ? '#60c2e8' : '#014ecc')
    def foreground = (metric == 'lddt' && score < 0.9) || (metric == 'tm' && score >= 0.3 && score < 0.5) ? '#222' : '#fff'
    "<span style=\"display:inline-block;min-width:4.3em;padding:.1em .35em;text-align:center;border-radius:.2em;background:${colour};color:${foreground}\">${String.format(java.util.Locale.ROOT, '%.3f', score)}</span>"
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

    // Only scored seeds covering at least 80% of the reference contribute to method comparisons.
    // Other rows remain visible in the separate problems table and in the canonical CSV.
    ch_valid_benchmark_rows = ch_benchmark_rows.map { rows -> rows.findAll { row -> isValidBenchmarkResult(row) } }

    // One expandable parent entry per sample shows its highest-median-TM method, with method
    // variants presented in the nested HTML table.
    ch_multiqc_methods = ch_valid_benchmark_rows
        .filter { rows -> rows }
        .map { rows ->
            def methods = rows.groupBy { row -> [row.sample.toString(), row.mode.toString(), row.msa_type?.toString() ?: 'unspecified'] }
                .collect { key, seeds ->
                    def tm = benchmarkStats(seeds*.tm_score)
                    def lddt = benchmarkStats(seeds*.lddt)
                    def scored = seeds*.scored_residues.findAll { value -> value instanceof Number }.collect { value -> value as int }
                    def references = seeds*.reference_residues.findAll { value -> value instanceof Number }.collect { value -> value as int }.unique()
                    def requestedSeeds = seeds.collect { row ->
                        row.seed == null ? 'No seed' : row.seed.toString()
                    }.unique().sort()
                    def scoredRange = scored ? (scored.min() == scored.max() ? "${scored[0]}" : "${scored.min()}–${scored.max()}") : 'unknown'
                    def referenceRange = references ? references.join('–') : 'unknown'
                    [
                        sample: key[0], method: key[1], msa_strategy: key[2],
                        valid_seeds: seeds.size(), requested_seeds: requestedSeeds.join(', '),
                        residues: "${scoredRange} / ${referenceRange}",
                        reference_coverage: seeds*.reference_coverage.sum() / seeds.size(),
                        tm_median: tm.median, tm_mean: tm.mean, tm_min: tm.min, tm_max: tm.max,
                        lddt_median: lddt.median, lddt_mean: lddt.mean, lddt_min: lddt.min, lddt_max: lddt.max,
                        weights: seeds*.weights_id.findAll { value -> value }.unique().join(', ') ?: 'unspecified',
                        configuration_ids: seeds*.configuration_id.findAll { value -> value }.unique().sort(),
                    ]
                }
            def data = [:]
            def html = new StringBuilder('<div class="proteinfold-benchmark-methods">')
            methods.groupBy { row -> row.sample }.sort().each { sample, sampleMethods ->
                def ordered = sampleMethods.sort { a, b ->
                    (b.tm_median <=> a.tm_median) ?: (a.method <=> b.method) ?: (a.msa_strategy <=> b.msa_strategy)
                }
                def winners = ordered.findAll { row -> row.tm_median == ordered[0].tm_median }
                def winnerNames = winners.size() == 1
                    ? winners[0].method
                    : winners.collect { row -> "${row.method} [${row.msa_strategy}]" }.join(' = ')
                def parent = ordered[0] + [method: winnerNames]
                if (winners.size() > 1) {
                    // Means and ranges are method-specific and would be misleading on a tied parent row.
                    parent += [
                        msa_strategy: winners*.msa_strategy.unique().join(' = '), valid_seeds: null,
                        requested_seeds: 'See method rows', residues: 'See method rows', reference_coverage: null,
                        tm_mean: null, tm_min: null, tm_max: null,
                        lddt_median: null, lddt_mean: null, lddt_min: null, lddt_max: null,
                        weights: null, configuration_ids: [],
                    ]
                }
                data[sample] = [winner: parent, methods: ordered]

                html << '<details style="margin:.5em 0;border:1px solid #ddd;border-radius:.3em;padding:.55em .75em">'
                html << "<summary style=\"cursor:pointer\"><strong>${benchmarkHtmlEscape(sample)}</strong> &mdash; ${benchmarkHtmlEscape(winnerNames)}; median TM-score ${benchmarkHtmlScore(parent.tm_median, 'tm')}</summary>"
                html << '<div class="table-responsive" style="margin-top:.75em"><table class="table table-sm table-hover"><thead><tr>'
                html << '<th>Method</th><th>MSA</th><th>Runs</th><th>Requested seed</th><th>Scored / reference</th><th>Coverage</th><th>TM median</th><th>TM mean</th><th>TM min</th><th>TM max</th><th>lDDT median</th><th>lDDT mean</th><th>Details</th></tr></thead><tbody>'
                ordered.each { row ->
                    html << '<tr>'
                    html << "<td>${benchmarkHtmlEscape(row.method)}</td><td>${benchmarkHtmlEscape(row.msa_strategy)}</td><td>${row.valid_seeds}</td><td>${benchmarkHtmlEscape(row.requested_seeds)}</td><td>${benchmarkHtmlEscape(row.residues)}</td>"
                    html << "<td>${benchmarkHtmlNumber(row.reference_coverage)}</td><td>${benchmarkHtmlScore(row.tm_median, 'tm')}</td><td>${benchmarkHtmlScore(row.tm_mean, 'tm')}</td><td>${benchmarkHtmlScore(row.tm_min, 'tm')}</td><td>${benchmarkHtmlScore(row.tm_max, 'tm')}</td>"
                    html << "<td>${benchmarkHtmlScore(row.lddt_median, 'lddt')}</td><td>${benchmarkHtmlScore(row.lddt_mean, 'lddt')}</td>"
                    def configurationIds = row.configuration_ids.collect { id -> "<code>${benchmarkHtmlEscape(id)}</code>" }.join('<br>')
                    html << "<td><details><summary>More</summary><small>lDDT min: ${benchmarkHtmlScore(row.lddt_min, 'lddt')}<br>lDDT max: ${benchmarkHtmlScore(row.lddt_max, 'lddt')}<br>Weights: ${benchmarkHtmlEscape(row.weights)}<br>Configurations (${row.configuration_ids.size()}):<br>${configurationIds}</small></details></td></tr>"
                }
                html << '</tbody></table></div></details>'
            }
            html << '</div>'
            def content = [
                id: 'proteinfold_benchmark_methods',
                section_name: 'Benchmark to reference structure',
                description: 'Each sample shows the method with the highest median TM-score against its reference structure. Expand the sample to compare methods. Statistics include only benchmark runs with at least 80% reference coverage.',
                plot_type: 'html',
                data: html.toString(),
                benchmark_data: data,
            ]
            groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(content)) + '\n'
        }
        .collectFile(name: 'proteinfold_benchmark_methods_mqc.json', newLine: false)

    // Aggregate comparison across all samples while retaining every valid seed as a box-plot point.
    ch_multiqc_tm_plot = ch_valid_benchmark_rows
        .filter { rows -> rows }
        .map { rows ->
            def methods = rows.groupBy { row -> [row.mode.toString(), row.msa_type?.toString() ?: 'unspecified'] }
            def data = methods.collectEntries { key, seeds ->
                def label = "${benchmarkMultiqcLabel(key[0])} [${benchmarkMultiqcLabel(key[1])}]".toString()
                [(label): seeds*.tm_score.collect { value -> value as double }.sort()]
            }.sort()
            def content = [
                id: 'proteinfold_benchmark_tm_distribution',
                section_name: 'TM-score distribution to reference',
                description: 'Each point is one benchmark result against a reference structure with at least 80% reference coverage. Boxes aggregate all valid samples and runs for each method.',
                plot_type: 'box',
                pconfig: [
                    id: 'proteinfold_benchmark_tm_boxplot', title: 'TM-score to reference by prediction method',
                    xlab: 'TM-score', xmin: 0, xmax: 1, sort_by_median: true, boxpoints: 'all',
                    x_bands: [
                        [from_: 0, to: 0.3, color: '#d73027', opacity: 0.12],
                        [from_: 0.3, to: 0.5, color: '#fdae61', opacity: 0.12],
                        [from_: 0.5, to: 1, color: '#1a9850', opacity: 0.12],
                    ],
                ],
                data: data,
            ]
            groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(content)) + '\n'
        }
        .collectFile(name: 'proteinfold_benchmark_tm_distribution_mqc.json', newLine: false)

    // Collapse all excluded seeds to one diagnostic row per sample and method/MSA variant.
    ch_multiqc_problems = ch_benchmark_rows
        .map { rows -> rows.findAll { row -> !isValidBenchmarkResult(row) } }
        .filter { rows -> rows }
        .map { rows ->
            def data = rows.groupBy { row -> [row.sample.toString(), row.mode.toString(), row.msa_type?.toString() ?: 'unspecified'] }.collectEntries { key, excluded ->
                def reasons = excluded.collect { row ->
                    if (row.failure_reason) return row.failure_reason
                    if (row.evaluation_status != 'scored') return row.evaluation_status
                    if (!(row.reference_coverage instanceof Number)) return 'missing_reference_coverage'
                    if (row.reference_coverage < 0.8) return 'reference_coverage_below_0.8'
                    'invalid_scores'
                }.groupBy { reason -> reason }.collect { reason, matches -> matches.size() > 1 ? "${reason} (${matches.size()})" : reason }
                def coverages = excluded*.reference_coverage.findAll { value -> value instanceof Number }
                def label = "${benchmarkMultiqcLabel(key[0])} | ${benchmarkMultiqcLabel(key[1])} [${benchmarkMultiqcLabel(key[2])}]".toString()
                [(label): [
                    sample: benchmarkHtmlEscape(key[0]), method: benchmarkHtmlEscape(key[1]),
                    msa_strategy: benchmarkHtmlEscape(key[2]), affected_seeds: excluded.size(),
                    statuses: benchmarkHtmlEscape(excluded*.evaluation_status.findAll { value -> value }.unique().join(', ')),
                    reasons: benchmarkHtmlEscape(reasons.join('; ')),
                    minimum_reference_coverage: coverages ? coverages.min() : null,
                ]]
            }
            def content = [
                id: 'proteinfold_benchmark_problems',
                section_name: 'Problematic predictions - benchmarks',
                description: 'One row per sample, method, and MSA strategy summarising failed, unsupported, missing, invalid, or low-coverage seeds excluded from method comparison.',
                plot_type: 'table',
                pconfig: [id: 'proteinfold_benchmark_problems_table', title: 'Excluded benchmark results'],
                headers: [
                    sample: [title: 'Sample', description: 'Samplesheet identifier'],
                    method: [title: 'Method', description: 'Prediction method'],
                    msa_strategy: [title: 'MSA', description: 'Reported MSA strategy'],
                    affected_seeds: [title: 'Seeds', description: 'Number of excluded seeds', format: '{:,.0f}'],
                    statuses: [title: 'Status', description: 'Evaluation statuses represented'],
                    reasons: [title: 'Reason', description: 'Failure or exclusion reasons, with repeated counts'],
                    minimum_reference_coverage: [title: 'Minimum coverage', description: 'Lowest available reference coverage', min: 0, max: 1, format: '{:,.3f}'],
                ],
                data: data,
            ]
            groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(content)) + '\n'
        }
        .collectFile(name: 'proteinfold_benchmark_problems_mqc.json', newLine: false)

    ch_multiqc = ch_multiqc_methods.mix(ch_multiqc_tm_plot, ch_multiqc_problems)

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
