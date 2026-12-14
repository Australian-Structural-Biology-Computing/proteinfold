import groovy.json.JsonOutput
import java.security.MessageDigest

/** Reporting identities, not inference controls. Explicit labels describe supplied weights/MSAs. */
class BenchmarkMetadata {
    // Public tokens from main.nf. These all use COLABFOLD2_INFERENCE, including
    // the bare tokens whose names have no relationship to their parameter prefix.
    private static final List COLABFOLD2_MODES = [
        'colabfold2-alphafold3', 'colabfold2-boltz2', 'openfold3', 'openbind0',
        'protenix2', 'chai1', 'intellifold2', 'opendde', 'rosettafold3', 'esmfold2'
    ]

    private static final Map MODE_SETTINGS = [
        alphafold2: ['alphafold2_db', 'alphafold2_full_dbs', 'alphafold2_model_preset',
            'alphafold2_max_template_date', 'alphafold2_params_prefix', 'uniref30_prefix'],
        alphafold3: ['alphafold3_db', 'alphafold3_params_path'],
        boltz: ['boltz_db', 'boltz_model', 'boltz_use_potentials', 'boltz_use_kernels'],
        colabfold: ['colabfold_db', 'colabfold_num_recycles', 'colabfold_use_amber',
            'colabfold_use_gpu_relax', 'colabfold_use_templates', 'colabfold_params_prefix'],
        esmfold: ['esmfold_db', 'esmfold_num_recycles', 'esmfold_params_path',
            'esmfold_3B_v1', 'esm2_t36_3B_UR50D', 'esm2_t36_3B_UR50D_contact_regression']
    ]

    // Resource stems are explicit dependencies, not a wildcard over params.
    // Keep both configured paths and download sources as declared provenance;
    // these are not checksums or a claim that every resource was used per sample.
    private static final Map MODE_RESOURCES = [
        alphafold2: ['alphafold2_bfd', 'alphafold2_small_bfd', 'alphafold2_params',
            'alphafold2_mgnify', 'alphafold2_pdb70', 'alphafold2_pdb_mmcif',
            'alphafold2_pdb_obsolete', 'alphafold2_uniref30', 'alphafold2_uniref90',
            'alphafold2_pdb_seqres'],
        alphafold3: ['alphafold3_small_bfd', 'alphafold3_mgnify', 'alphafold3_pdb_mmcif',
            'alphafold3_uniref90', 'alphafold3_pdb_seqres', 'alphafold3_uniprot',
            'alphafold3_rnacentral', 'alphafold3_nt_rna', 'alphafold3_rfam'],
        boltz: ['boltz_ccd', 'boltz_model', 'boltz2_aff', 'boltz2_conf', 'boltz2_mols'],
        colabfold: ['colabfold_alphafold2_params']
    ]

    /** Declared configuration for this public mode, independent of other selected modes. */
    static Map settingsFor(String mode, Map params, Map environment = System.getenv()) {
        def keys = ['random_seed', 'use_gpu', 'split_fasta'] + (MODE_SETTINGS[mode] ?: [])
        (MODE_RESOURCES[mode] ?: []).each { resource ->
            keys.addAll(["${resource}_path".toString(), "${resource}_link".toString()])
        }
        if (mode == 'alphafold2') {
            keys.addAll(['alphafold2_uniprot_path', 'alphafold2_uniprot_sprot_link',
                'alphafold2_uniprot_trembl_link'])
        }
        if (mode in COLABFOLD2_MODES) {
            keys.addAll(['colabfold_db', 'colabfold_num_recycles', 'colabfold2_params_path',
                'colabfold2_weights_precision', 'colabfold2_kernel_backend'])
            if (mode == 'esmfold2') keys.add('esmfold2_model')
        }
        if (mode in ['colabfold', 'boltz'] || mode in COLABFOLD2_MODES) {
            keys.add('use_msa_server')
            if (params.use_msa_server) {
                keys.add('msa_server_url')
            } else {
                keys.addAll(['colabfold_db', 'colabfold_envdb_path', 'colabfold_uniref30_path',
                    'colabfold_db_link', 'colabfold_uniref30_link', 'colabfold_create_index',
                    'colabfold_db_load_mode'])
                if (mode == 'colabfold') keys.add('msa_batch_size')
                // Only these two workflows read cached MSAs. ColabFold2 searches afresh.
                if (mode in ['colabfold', 'boltz']) {
                    keys.add('use_msa_cache')
                    if (params.use_msa_cache == null || params.use_msa_cache.toString().toBoolean()) {
                        keys.addAll(['msa_cache_dir', 'msa_cache_id', 'msa_cache_tool_id',
                            'boltz_msa_cache_dir', 'boltz_msa_cache_id', 'boltz_msa_cache_tool_id'])
                    }
                }
            }
        }
        def settings = new TreeMap()
        keys.unique().each { key ->
            // containsKey avoids warnings for absent Nextflow parameters; retain false and zero.
            if (params.containsKey(key)) settings[key] = params[key]
        }
        // MsaCache also accepts an environment fallback. Record it when active;
        // otherwise changing the cache could leave the configuration ID unchanged.
        if (keys.contains('msa_cache_dir') && !params.msa_cache_dir &&
            !params.boltz_msa_cache_dir && environment.PROTEINFOLD_MSA_CACHE_DIR) {
            settings.msa_cache_dir = environment.PROTEINFOLD_MSA_CACHE_DIR
        }
        return settings
    }

    static String csvCell(Object value) {
        def text = value == null ? '' : value.toString()
        return text.contains(',') || text.contains('"') || text.contains('\n') || text.contains('\r')
            ? '"' + text.replace('"', '""') + '"' : text
    }

    static Object canonical(Object value) {
        if (value instanceof Map) {
            def result = new TreeMap()
            value.each { key, entry -> result[key.toString()] = canonical(entry) }
            return result
        }
        if (value instanceof List) return value.collect { canonical(it) }
        return value
    }

    static String digest(Object value) {
        MessageDigest.getInstance('SHA-256').digest(JsonOutput.toJson(canonical(value)).getBytes('UTF-8')).encodeHex().toString()
    }

    static Map describe(Map meta, Map params) {
        def mode = meta.model.toString()
        def labels = (params.benchmark_methods ?: [:])[mode] ?: [:]
        def overrides = meta.benchmark_settings ?: [:]
        // Select conditional dependencies using the prediction's controls, then
        // retain any explicitly supplied custom settings as well.
        def settings = settingsFor(mode, params + overrides)
        settings.putAll(overrides)
        def weights = labels.weights_id ?: 'unspecified'
        def msa = meta.msa_type ?: labels.msa_type ?: meta.msa_short?.toString() ?:
            (mode == 'esmfold' ? 'query_only' : 'unspecified')
        def method = [mode: mode, weights_id: weights, msa_type: msa]
        def methodId = digest(new TreeMap(method))
        def configuration = [method_id: methodId, settings: settings]
        [method_id: methodId, configuration_id: digest(new TreeMap(configuration)),
         weights_id: weights, msa_type: msa, seed: settings.random_seed,
         selection_rule: 'model_selected_top_rank', settings: settings]
    }
}
