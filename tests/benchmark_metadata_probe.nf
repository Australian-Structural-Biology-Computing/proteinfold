include { workflowVersionToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

// Pure metadata checks: no inference, downloads, or scorer container required.
def benchmarkIdentityPairs(List cases) {
    cases.collect { entry ->
        def meta = [model: entry.mode] + (entry.meta ?: [:])
        [name: entry.name ?: "${entry.mode}/${entry.change.keySet().join(',')}",
         before: BenchmarkMetadata.describe(meta, entry.base ?: [:]),
         after: BenchmarkMetadata.describe(meta, (entry.base ?: [:]) + entry.change)]
    }
}

def benchmarkMsaSources(Map options) {
    ['mmseqs', 'af2msa', 'af3msa', 'server', 'byo'].collectEntries { source ->
        [(source): BenchmarkMetadata.describe([model: 'openfold3', msa_short: source], options)]
    }
}

def benchmarkIdentityContract() {
    def original = [random_seed: 7, colabfold_num_recycles: 4, use_gpu: false]
    def overrides = [random_seed: 0, custom: [z: false, a: [2, 1]]]
    def meta = [id: 'first', model: 'esmfold2', msa_type: 'sample-msa', benchmark_settings: overrides]
    def labelled = original + [benchmark_methods: [esmfold2: [weights_id: 'weights-v1', msa_type: 'mode-msa']]]
    def first = BenchmarkMetadata.describe(meta, labelled)
    def reversedParams = labelled.entrySet().toList().reverse().collectEntries { [(it.key): it.value] }
    def reorderedMeta = meta + [id: 'second', benchmark_settings: [custom: [a: [2, 1], z: false], random_seed: 0]]
    def reordered = BenchmarkMetadata.describe(reorderedMeta, reversedParams)
    assert first == reordered
    assert first.seed == 0
    assert first.settings.use_gpu == false
    assert first.msa_type == 'sample-msa'
    assert first.weights_id == 'weights-v1'
    assert original.random_seed == 7
    assert overrides == [random_seed: 0, custom: [z: false, a: [2, 1]]]
    assert meta.benchmark_settings == overrides
    def changedMeta = meta + [benchmark_settings: [random_seed: 0, custom: [z: false, a: [1, 2]]]]
    def changed = BenchmarkMetadata.describe(changedMeta, labelled)
    assert changed.configuration_id != first.configuration_id
    assert changed.method_id == first.method_id
    def changedLabels = original + [benchmark_methods: [esmfold2: [weights_id: 'weights-v2', msa_type: 'mode-msa']]]
    def weights = BenchmarkMetadata.describe(meta, changedLabels)
    assert weights.method_id != first.method_id
    assert weights.configuration_id != first.configuration_id
    def msa = BenchmarkMetadata.describe(meta + [msa_type: 'other-msa'], labelled)
    assert msa.method_id != first.method_id
    assert msa.configuration_id != first.configuration_id
    assert BenchmarkMetadata.describe([model: 'esmfold2'], [:]).msa_type == 'mmseqs'
    assert BenchmarkMetadata.describe([model: 'boltz2', msa_short: 'server', msa_type: 'sample-label'],
        [benchmark_methods: [boltz2: [msa_type: 'mode-label']]]).msa_type == 'sample-label'
    assert BenchmarkMetadata.describe([model: 'boltz2', msa_short: 'server'],
        [benchmark_methods: [boltz2: [msa_type: 'mode-label']]]).msa_type == 'mode-label'
    assert BenchmarkMetadata.describe([model: 'esmfold2'], [:]).seed == null
    assert BenchmarkMetadata.describe([model: 'esmfold2'], [benchmark_methods: null]) == BenchmarkMetadata.describe([model: 'esmfold2'], [benchmark_methods: [:]])
    def server = BenchmarkMetadata.describe([model: 'boltz2', benchmark_settings: [use_msa_server: true]],
        [use_msa_server: false, colabfold_envdb_path: '/unused', msa_server_url: 'https://example.org/msa'])
    assert server.settings.msa_tool == 'msa_server'
    assert server.settings.msa_server_url == 'https://example.org/msa'
    assert !server.settings.containsKey('colabfold_envdb_path')
    assert BenchmarkMetadata.csvCell(0) == '0'
    assert BenchmarkMetadata.csvCell(false) == 'false'
    assert BenchmarkMetadata.csvCell(null) == ''
    assert BenchmarkMetadata.csvCell('a,"b"') == '"a,""b"""'
    def cacheEnvironment = [PROTEINFOLD_MSA_CACHE_DIR: '/cache/from-env']
    assert BenchmarkMetadata.settingsFor('boltz2', [:], cacheEnvironment).msa_cache_dir == '/cache/from-env'
    assert BenchmarkMetadata.settingsFor('boltz2', [msa_cache_dir: '/cache/explicit'], cacheEnvironment).msa_cache_dir == '/cache/explicit'
    assert !BenchmarkMetadata.settingsFor('boltz2', [use_msa_cache: false], cacheEnvironment).containsKey('msa_cache_dir')
    assert !BenchmarkMetadata.settingsFor('alphafold2', [use_msa_server: true], cacheEnvironment).containsKey('msa_cache_dir')
    assert BenchmarkMetadata.settingsFor('openfold3', [:], cacheEnvironment).msa_cache_dir == '/cache/from-env'
    assert !BenchmarkMetadata.settingsFor('openfold3', [msa_tool: 'alphafold3_msa'], cacheEnvironment).containsKey('msa_cache_dir')
    assert BenchmarkMetadata.describe([model: 'openfold3'], [msa_tool: 'alphafold3_msa']).configuration_id !=
        BenchmarkMetadata.describe([model: 'openfold3'], [msa_tool: 'colabfold_search']).configuration_id
    file("${params.outdir}/versions.yml").text = workflowVersionToYAML()
    return true
}
