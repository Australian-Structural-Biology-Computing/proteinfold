import groovy.json.JsonOutput
import java.security.MessageDigest

/** Reporting identities, not inference controls. Explicit labels describe supplied weights/MSAs. */
class BenchmarkMetadata {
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
        def settings = new TreeMap()
        params.each { key, value ->
            if (key.toString().startsWith(mode + '_') || key in [
                'random_seed', 'use_msa_server', 'msa_server_url', 'msa_cache_id', 'msa_cache_tool_id'
            ] || ((mode.startsWith('colabfold') || mode in ['opendde', 'esmfold2']) && key.toString().startsWith('colabfold_')) ||
                ((mode.startsWith('colabfold2') || mode in ['opendde', 'esmfold2']) &&
                    key.toString().startsWith('colabfold2_'))) {
                settings[key.toString()] = value
            }
        }
        settings.putAll(meta.benchmark_settings ?: [:])
        def weights = labels.weights_id ?: 'unspecified'
        def msa = meta.msa_type ?: labels.msa_type ?: (mode == 'esmfold' ? 'query_only' : 'unspecified')
        def method = [mode: mode, weights_id: weights, msa_type: msa]
        def methodId = digest(new TreeMap(method))
        def configuration = [method_id: methodId, settings: settings]
        [method_id: methodId, configuration_id: digest(new TreeMap(configuration)),
         weights_id: weights, msa_type: msa, seed: settings.random_seed,
         selection_rule: 'model_selected_top_rank', settings: settings]
    }
}
