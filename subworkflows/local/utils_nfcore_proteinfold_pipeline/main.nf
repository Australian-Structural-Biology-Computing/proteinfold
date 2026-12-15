//
// Subworkflow with functionality specific to the nf-core/proteinfold pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'
include { logColours                } from '../../nf-core/utils_nfcore_pipeline'

//
// Sample IDs are sanitised exactly once, at ingestion, to colabfold's
// safe_filename alphabet [A-Za-z0-9_.-]: colabfold_batch names every query
// and output after the sanitised sample id, so sanitising on arrival makes
// meta.id directly usable as a file-name component everywhere downstream.
// No other code path may sanitise or re-validate: meta.id is trusted from
// here on. Two raw IDs that sanitise to the same value would collide inside
// colabfold's job naming anyway, so they are rejected at ingestion rather
// than silently merging downstream.
//
def sanitiseSampleId(id) {
    (id as String).replaceAll(/[^A-Za-z0-9_.-]/, '_')
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    def colors = logColours(monochrome_logs)

    def before_text = ""
    def after_text = ""
    before_text = """
-${colors.dim}----------------------------------------------------${colors.reset}-
                                        ${colors.green},--.${colors.black}/${colors.green},-.${colors.reset}
${colors.blue}        ___     __   __   __   ___     ${colors.green}/,-._.--~\'${colors.reset}
${colors.blue}  |\\ | |__  __ /  ` /  \\ |__) |__         ${colors.yellow}}  {${colors.reset}
${colors.blue}  | \\| |       \\__, \\__/ |  \\ |___     ${colors.green}\\`-._,-`-,${colors.reset}
                                        ${colors.green}`._,._,\'${colors.reset}
${colors.purple}  nf-core/proteinfold ${workflow.manifest.version}${colors.reset}
-${colors.dim}----------------------------------------------------${colors.reset}-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/proteinfold/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        false
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    validateInputParameters()

    //
    // Create channel from input file provided through input
    //
    def sample_entries = samplesheetToList(input, "assets/schema_input.json")
    def sample_ids = sample_entries.collect { item ->
        def meta = item[0]
        meta.id ?: meta.sequence
    }
    if (sample_ids.size() != sample_ids.toSet().size()) {
        error("Duplicate sample IDs are not allowed: ${sample_ids}")
    }
    def sanitised_ids = sample_ids.collect { sanitiseSampleId(it) }
    if (sanitised_ids.size() != sanitised_ids.toSet().size()) {
        error("Sample IDs collide after sanitisation to colabfold's job-name alphabet [A-Za-z0-9_.-]: ${sample_ids}")
    }
    ch_samplesheet = channel.fromList(sample_entries)

    ch_samplesheet = ch_samplesheet
        .map { item ->
            def meta = item[0]
            def fasta = item[1]
            def msa = item.size() > 2 ? item[2] : null
            // This mapping supports legacy samplesheets that use 'sequence' as metadata.
            // If meta.id is missing or empty, meta.sequence is used as the identifier.
            def identifier = sanitiseSampleId(meta.id ? meta.id : meta.sequence)
            def normalized_meta = [id: identifier]
            if (meta.msa_type) normalized_meta.msa_type = meta.msa_type
            if (meta.reference) {
                if (params.split_fasta) {
                    error("The 'reference' samplesheet column cannot be used with --split_fasta.")
                }
                normalized_meta.reference = meta.reference
            }
            if (msa) {
                if (params.split_fasta) {
                    error("The 'msa' samplesheet column cannot be used with --split_fasta.")
                }
                normalized_meta.msa = msa
            }
            return [normalized_meta, fasta]
        }

    if (params.split_fasta) {
        ch_samplesheet = ch_samplesheet.map { meta, fasta ->
            validateFasta(fasta)
            [meta, fasta]
        }

        // Split the fasta file into individual files for each sequence
        ch_samplesheet
            .map { meta, fasta -> [meta.id, fasta] }
            .splitFasta( record: [header: true, sequence: true], elem: 1 )
            .collectFile { sample_id, item ->
                [ "${cleanHeader(sample_id.toString())}_${cleanHeader(item["header"])}.fa", ">" + cleanHeader(item["header"]) + '\n' +item["sequence"] ]
            }
            .map {
                file -> [[id: sanitiseSampleId(file.baseName)], file]
            }
            .set { ch_samplesheet }
    }

    emit:
    samplesheet  = ch_samplesheet
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete = {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError = {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    def requestedModes = (params.mode instanceof List ? params.mode : params.mode.split(",")).collect { mode -> mode.toString().trim().toLowerCase() }

    if (requestedModes.contains("alphafold3")) {
        alphafold3Warn(log)
    }

}

def modeChannel(ch, mode) {
    return ch.map { meta, value ->
        def meta_clone = meta.clone()
        meta_clone.model = mode
        [ meta_clone, value ]
    }
}

//
// Collect the per-model metric TSVs that the MultiQC custom content consumes.
// `metric_channels` is a List of [name, channel] pairs. Each channel yields a
// tuple whose [1] and [2] fields are the meta map and the metric file; pinning
// that position is what makes this safe for emits with extra trailing fields
// (boltz emits 5, alphafold2 4). The first non-empty channel seeds the fold and
// the rest are mixed in one at a time, because mix() is a channel operator -- it
// does not exist on ArrayList.
//
// Summarise a batch of sample metas into a bounded task tag: small batches
// keep the full id list, large ones show the first three ids plus the
// remaining count so a 1000-sample batch does not become a 10 kB tag.
def batchTag(batch_metas) {
    def ids = (batch_metas instanceof Collection ? batch_metas.collect() : [batch_metas])
        .collect { (it.id as String) }
    if (ids.size() <= 3) {
        return "batch_${ids.join('_')}"
    }
    return "batch_${ids[0]}_${ids[1]}_${ids[2]}+${ids.size() - 3}more"
}

//
// Group a pre-keyed per-sample channel into batch tuples shared by every
// batched process. Rows are [group_key, meta, value...] tuples: rows whose
// group keys differ never share a batch (e.g. inference keys by model type
// and weights directory; a constant key puts every sample in one sequence
// of batches). Rows are sorted by meta.id inside each batch so tasks are
// deterministic, and a batch size of -1 collapses the run into a single
// batch. Emits [List<Map> metas, List values...] with one values list per
// row slot. Value order inside each list matches the meta order, but
// batched outputs are matched back to samples by file name (see
// matchBatchSample), never by position.
//
// The group key is derived by the caller: `nextflow lint` cannot track
// def-function parameters captured inside operator closures.
//
def batchInputs(ch, batch_size) {
    if (batch_size == 0 || batch_size < -1) {
        error("Batch size must be -1 or a positive integer, got ${batch_size}")
    }
    return ch
        // Private copies: rows travel through nextflow operators that may
        // share buffers across concurrent consumers.
        .map { row -> new ArrayList(row) }
        .groupTuple(by: 0)
        .flatMap { batched ->
            def width = batched.size() - 1
            def n = batched[1].size()
            def rows = new ArrayList((0..<n).collect { i -> (0..<width).collect { j -> batched[j + 1][i] } })
            def sorted = rows.sort { a, b -> (a[0].id as String) <=> (b[0].id as String) }
            def effective = batch_size == -1 ? Math.max(1, sorted.size()) : batch_size
            sorted.collate(effective).collect { batch ->
                (0..<width).collect { j -> new ArrayList(batch.collect { row -> row[j] }) }
            }
        }
}

def batchMergeInputs(ch_merge_input, analysis_batch) {
    // rows: [meta, searched MSA JSON, original input JSON]. One task per
    // analysis batch merges every row; samples that share an input file
    // stage it once and address it through the manifest.
    return batchInputs(ch_merge_input.map { meta, msa_json, original_json ->
        tuple('merge', meta, msa_json, original_json)
    }, analysis_batch)
        .map { metas, msa_jsons, originals ->
            def unique_originals = new ArrayList(originals).unique { it.toString() }
            if (unique_originals.collect { it.name }.toSet().size() != unique_originals.size()) {
                error("Samples in one merge batch share input file names; rename them or run with --msa_batch_size 1")
            }
            def manifest = [metas, msa_jsons, originals]
                .transpose()
                .collect { meta, msa_json, original_json -> "${meta.id}\t${msa_json.name}\t${original_json.name}" }
                .join('\n')
            [new ArrayList(metas), new ArrayList(msa_jsons), unique_originals, manifest]
        }
}

//
// Map a batch-produced file to its sample by matching the longest meta.id
// prefix (sample ids may be prefixes of one another, and batched tools name
// outputs after the sample id).
//
def matchBatchSample(batch_metas, filename) {
    def ids = new ArrayList(batch_metas).collect { it.id as String }.sort { -it.length() }
    def id = ids.find { filename.startsWith(it + '_') || filename.startsWith(it + '.') }
    if (id == null) {
        error("Batch output file '${filename}' does not match any sample in the batch (${ids.join(', ')})")
    }
    return new ArrayList(batch_metas).find { (it.id as String) == id }
}

// One file per sample: emit [meta, file] tuples.
def splitBatchSingleFiles(out_channel) {
    out_channel.flatMap { batch_meta, files ->
        def list = files instanceof List ? files : [files]
        list.collect { file -> [matchBatchSample(batch_meta, file.name), file] }
    }
}

// Several files per sample (ranked structures, score JSONs): emit [meta, [files]] sorted by rank.
def splitBatchGroupedFiles(out_channel) {
    out_channel.flatMap { batch_meta, files ->
        def list = files instanceof List ? files : [files]
        def grouped = list
            .collect { file -> [matchBatchSample(batch_meta, file.name), file] }
            .groupBy { it[0] }
        // Private copy: the batch metadata list is shared across concurrent
        // consumers of the same task output.
        new ArrayList(batch_meta).collect { meta ->
            def sample_files = (grouped[meta] ?: []).collect { it[1] }.sort { file ->
                def matcher = file.name =~ /_rank_(\d+)_/
                matcher.find() ? matcher.group(1).toInteger() : Integer.MAX_VALUE
            }
            [meta, sample_files]
        }
    }
}

def collectMultiqcMetrics(metric_channels) {
    // The metric tuples carry their own meta, whose model field names the
    // public mode; grouping collapses every sample of a mode into one
    // tuple keyed by that mode, which is what MULTIQC consumes.
    def acc = null
    metric_channels.each { entry ->
        // Index form: some metric emits carry trailing fields (e.g. the MSA
        // coverage plot), so positional destructuring would fail.
        def ch = entry[1].map { it -> [it[0].model, it[1]] }
        acc = acc == null ? ch : acc.mix(ch)
    }
    if (acc == null) {
        return channel.empty()
    }
    return acc
        .unique { entry -> entry[1] }
        .groupTuple()
        .map { model, paths ->
            [ [id: model, model: model], paths.flatten() ]
        }
}

// Join predictor outputs into the ModelCIF assembly input. Every backend
// emits the PAE/PTM/IPTM metrics; the MSA is the one input that can be
// absent (the ESMFold2 language-model variants), which the inference task
// signals with a zero-size MSA TSV that lands in missing_metrics.
def modelcifInput(structs, msa, plddt, pae, ptm, iptm, versions, softwareDetails, msaTool) {
    structs
        .join(msa)
        .join(plddt)
        .join(pae)
        .join(ptm)
        .join(iptm)
        .combine(versions)
        .map { values ->
            def modelcifMeta = values[0].clone()
            modelcifMeta.msa_tool = msaTool
            modelcifMeta.missing_metrics = [java.nio.file.Files.size(values[2]) == 0 ? 'msa' : null].findAll()
            [modelcifMeta] + values[1..-1] + [softwareDetails]
        }
}

def countMolecularEntitiesInFasta(fasta) {
    return fasta.text
        .readLines()
        .count { line -> line.trim().startsWith('>') }
}

def resolveModelPresetByFastaEntities(fasta, monomerPreset, multimerPreset = 'multimer') {
    return countMolecularEntitiesInFasta(fasta) > 1 ? multimerPreset : monomerPreset
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()
    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

def cleanHeader(header) {
    return header
        .replaceAll(" ", "_")
        .replaceAll("/","_")
        .replaceAll(",", "")
        .replaceAll(";","")
        .replaceAll("\\|","_")
}

def validateFasta(fasta) {
    def lines = fasta.text.readLines()
    // extract headers
    def headers = lines.findAll { it -> it.startsWith('>') }
    // if headers are not unique, throw an error
    if (headers.size() != headers.unique().size()) {
        throw new Exception("Invalid FASTA file. The headers are not unique.")
    }
    // check headers that are malformed
    headers.each { header ->
        if (header =~ /[ \t;,\/]/) {
            // warn user that the header contains special characters
            log.warn "The header ${header} contains special characters. They have been automatically removed."
        }
    }
}

//
// Print a warning when using Alphafold3
//
def alphafold3Warn(log) {
    log.warn "=============================================================================\n" +
        "  You are using AlphaFold3 mode.\n" +
        "  Be aware that the predicted structures can not be used for commercial purposes.\n" +
        "  More information here: \"https://github.com/google-deepmind/alphafold3/blob/main/README.md#alphafold-3-source-code-and-model-parameters.\"\n" +
        "==================================================================================="
}
