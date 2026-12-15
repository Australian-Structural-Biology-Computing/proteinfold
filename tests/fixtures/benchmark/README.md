# Benchmark comparison fixture

`reference.pdb` contains chain A, residues 1–20, from the public RCSB 1UBQ
structure. `model_deformed.pdb` translates residues 11–20 by 5 Å along the
x-axis to create a deterministic lower-quality model while preserving the
sequence and local geometry.

With the OpenStructure 2.12.0 image pinned by `BENCHMARK_STRUCTURE`, comparing
the reference with itself gives lDDT/TM-score 1.0/1.0. Comparing the deformed
model gives 0.645/0.505.

`malformed.cif` deliberately lacks a mmCIF data block. The workflow must retain
it in JSON and CSV as `unreliable_prediction` with blank scores and continue
scoring the valid models.

Run the automated comparisons from the repository root inside the pinned
container:

```console
python3 -m unittest discover -s tests -p test_benchmark_structure.py
```

To run real scoring through the Nextflow subworkflow, including score and CSV
assertions and a snapshot of stable evaluation fields, run:

```console
nf-test test subworkflows/local/benchmark/tests/comparison.nf.test --profile +docker
```

Use `--profile +singularity` on systems with Singularity. The test selects
`test_nostub` itself and is included in regular CPU CI under
`ci_img_openstructure`; it needs no GPU, model weights, or external datasets.

To check configuration identities, missing-output rows, and CSV publishing
through the Nextflow benchmark subworkflow (stub scoring), run:

```console
nf-test test tests/benchmark_reporting.nf.test --profile test
```

To inspect a comparison JSON directly:

```console
python3 bin/benchmark_structure.py \
    --model tests/fixtures/benchmark/model_deformed.pdb \
    --reference tests/fixtures/benchmark/reference.pdb \
    --output benchmark.json
jq '{lddt, tm_score, chain_mapping, usalign_mapping}' benchmark.json
```
