# nf-core/proteinfold: Output

## Introduction

This document describes the user-facing output produced by the pipeline.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and predicts protein structures using the following methods:

- [AlphaFold2](https://github.com/google-deepmind/alphafold)
- [AlphaFold3](https://github.com/google-deepmind/alphafold3)
- [ColabFold](https://github.com/sokrypton/ColabFold)

See main [README.md](https://github.com/nf-core/proteinfold/blob/master/README.md) for a condensed overview of the steps in the pipeline, and the bioinformatics tools used at each step.

The directories listed below will be created in the output directory after the pipeline has finished. All paths are relative to the top-level results directory.

Exact subdirectories depend on the selected mode. A run will typically contain top-level directories such as `top_ranked_structures/`, `metrics/`, `multiqc/`, `reports/`, and `pipeline_info/`.

### Prediction outputs (all modes)

User-facing outputs are largely consistent across modes.

<details markdown="1">
<summary>Common output patterns</summary>

- `top_ranked_structures/<SEQUENCE NAME>_<MODE>_<MSA>.{pdb,cif}` (format depends on the selected mode; one file per sample)
- `metrics/<first sample of the batch>_<MODE>_<MSA>_metrics.jsonl.gz` (scalar metrics for every sample of the inference batch, one record per value)
- `metrics/<first sample of the batch>_<MODE>_<MSA>_metrics.npz` (pLDDT vectors and PAE matrices for every sample of the batch)
- `msa/<MSA TOOL>/<SEQUENCE NAME>.a3m` (raw MSA; see below)

</details>

### ColabFold2

Every selected mode folds the same MSA inputs and publishes its outputs under flat, per-sample file names that carry the mode and MSA-source tokens (e.g. `<SEQUENCE NAME>_boltz2_mmseqs.cif`), so multiple modes never collide.

<details markdown="1">
<summary>Output files</summary>

- `top_ranked_structures/<SEQUENCE NAME>_<MODE>_<MSA>.cif` (`.pdb` for the `alphafold2` modes) (top-ranked structure per input)
- `metrics/<first sample of the batch>_<MODE>_<MSA>_metrics.jsonl.gz` (scalar metrics for every sample in the batch)
- `metrics/<first sample of the batch>_<MODE>_<MSA>_metrics.npz` (pLDDT vectors and PAE matrices for every sample in the batch)
- `reports/<SEQUENCE NAME>_<MODE>_<MSA>_report.html` (interactive report per sample)
- `raw/` (published when `--save_intermediates` is enabled)

</details>

> [!NOTE]
> Select the ESMFold2 language-model variants with `--mode esmfold2 --esmfold2_model lm300m` or `--mode esmfold2 --esmfold2_model lm600m`. Confidence output depends on the checkpoint and runtime: pLDDT may contain finite scores or `n/a`, PAE may contain finite scores or `NaN`, and unavailable summary metrics remain empty.

### Packed metric stores (`*_colabfold2_metrics.jsonl.gz` / `.npz`)

All per-sequence metrics are written into two packed files per inference
batch instead of one small file per metric per sequence (which would exhaust
file-system inodes at genome scale). The batch is named after its first
sample; the stores hold every sample in the batch.

**`<first sample>_colabfold2_metrics.jsonl.gz`** - gzipped JSON Lines, one
record per scalar value:

```json
{"sample_id": "T1024", "rank": 1, "metric": "iptm", "chain_pair": null, "value": 0.712}
{"sample_id": "T1024", "rank": 1, "metric": "chainwise_ipsae", "chain_pair": "A:B", "value": 0.995}
{"sample_id": "T1024", "rank": 0, "metric": "msa_depth", "chain_pair": null, "value": 3}
```

`metric` is one of `ptm`, `iptm`, `ipsae`, `chainwise_iptm`,
`chainwise_ipsae` (the chainwise metrics carry a `chain_pair` label such as
`A:B`), `msa_depth` and `msa_length`. The `plddt_structure_only` record
(flags predictions without a confidence head) is described in the npz file
below.

**`<first sample>_colabfold2_metrics.npz`** - a compressed numpy archive
with one member per sequence and rank, keyed `<sample_id>|<rank>|<kind>`:

- `plddt`: 1-D float64 array of per-residue pLDDT values (rounded to 2
  decimals, in residue order).
- `pae`: 2-D float64 (n x n) PAE matrix per ranked model.

Read them with `numpy.load`; members decompress lazily. The stores are
consumed directly by the pipeline's own MultiQC summary, HTML reports and
ModelCIF assembly - no per-metric intermediate files are produced.

For quick inspection outside Python, the JSONL store is plain `zcat`/`grep`
text.

#### Example report plots

The report shows the top-ranked structure in a Molstar viewer beside the Predicted Aligned Error (PAE) matrix, with the MSA sequence-coverage plot underneath. The views are cross-linked: drag-selecting a block in the PAE matrix or a position range in the MSA coverage plot highlights the corresponding residues in the structure, and clicking a residue in the structure highlights it in the plots. The PAE heatmap is resampled with a proper area average (each plot pixel averages every token whose lane overlaps it), so blocks and diagonal stripes stay faithful when the matrix is drawn smaller than the token count. Hovering the PAE reports the expected position error in Ångströms for the residue pair; hovering the MSA reports sequence identity to the query and column coverage. A sequence panel shows each chain's residues as one-letter codes in a numbered grid whose row length adapts to the panel width in steps of ten (rows break at chain boundaries; ligands keep their residue names and are coloured by their chain id like every other chain), with the chain identity shown only by a coloured chip on a heading line above each chain (a Hide/Show toggle in the section header collapses the panel); clicking a residue or dragging a range there highlights it in the structure, the PAE matrix and the MSA coverage plot (Shift adds to the selection instead of replacing it, and removes a click or range that is already fully selected), and selections made in any other view highlight the corresponding residues in the sequence with a continuous band under the covered letters. Black separator lines mark the chain boundaries on both plots, and the MSA rows are ordered with the query (and the most similar sequences) at the top, drawn in the same rainbow colour scale as the previous static coverage plot. The MSA coverage plot embeds every sequence (no row subsampling) and resamples the full matrix into the plot area. In the ipSAE/ipTM colourings a click selects whole chains instead of single residues: a diagonal block selects that chain and an off-diagonal block selects both chains of the pair. Holding Shift while clicking or dragging in the PAE matrix or the MSA coverage plot adds the new selection to the current one instead of replacing it. Those colourings are click-only (dragging selects nothing), the selection itself persists across colouring switches (the structure, MSA and sequence keep their highlights), but residue-level bands are drawn on the matrix only in the PAE colouring - switching back to it re-draws the current selection with the same row/column bands it had before. Residues are coloured by pLDDT (from the B-factor column); a `pLDDT | Chain` toggle above the viewer (selected tabs are marked with a dark pill) switches to chain colouring where every atom of a chain stays within that chain's colour family — carbons take the chain colour itself (the same shared palette as the chain legend chips and the matrix axis bands, so each chain reads as the same colour across views) while every other atom keeps its default CPK element colour; ligand chains are treated identically, and the click-to-focus visual of a selected residue follows the active colouring as well.

Additional PAE features:

- **Ligand lanes:** non-protein tokens (ligands, cofactors, ions) are grouped into fixed-width lanes on both PAE axes, coloured by their chain id like the polymer chains; each chain of a multi-chain ligand prediction gets its own lane. The matrix works in the prediction's native token space: per-token chain ids from the prediction output (written into the PAE TSV by the metrics extraction) place chain boundaries and ligand lanes correctly even when ligands are scored one token per atom, and every token is mapped back onto its structure residue so cross-highlighting with the structure, MSA and sequence keeps working. Only a matrix without any token information falls back to the unlabelled mismatch warning. Hovering a ligand lane names the ligand and its PAE to the selected residue. The matrix is drawn in the standard PAE orientation: the first token sits in the top-left corner, so chain bands read in the same order on both axes.
- **Off-diagonal selection:** dragging a rectangle that spans two different chain blocks selects both the aligned (row) block and the scored (column) block — drawn as a horizontal band across the selected rows crossing a vertical band down the selected columns; a single-cell click selects the residue pair. Selections made from the structure or the MSA draw both bands through each selected residue.
- **Chainwise score overlay:** when chainwise ipSAE or ipTM values are available, a `PAE | ipTM | ipSAE` toggle above the matrix switches the block colouring from the PAE heatmap to the interface score of each chain pair (same-chain blocks are grey, unreported pairs near-white), with the score value printed on each reported block - in a label colour chosen by the block fill's luminance so it stays readable across the whole score ramp - and only when the block is large enough to hold it: small blocks such as the fixed-width ligand lanes stay clean and report their score on hover. The tooltips switch accordingly and the fallback chainwise tables only appear when no PAE matrix is available.

##### Sequence coverage

![Sequence coverage](images/sequence_coverage_proteinfold-v2.png?raw=true "Example sequence coverage plot")

##### Predicted Aligned Error (PAE)

![PAE](images/pae_proteinfold-v2.png?raw=true "Example PAE plot")

> The example figures above predate the current report layout, which shows the
> Molstar structure viewer beside the PAE matrix with the pLDDT colour legend
> instead of a separate per-residue pLDDT plot.

### Per-mode reports

<details markdown="1">
<summary>Output files</summary>

- `reports/`
  - `<SEQUENCE NAME>_<MODE>_report.html` (report per sequence)

</details>

### MultiQC report

<details markdown="1">
<summary>Output files</summary>

- `multiqc`
  - `*_multiqc_report.html`: Standalone HTML report(s) that can be viewed in your web browser.
  - `*_multiqc_report_data/`: Parsed report data for each corresponding MultiQC report.

</details>

[MultiQC](https://multiqc.info/docs/) is a visualisation tool that generates HTML report(s) summarising samples in your project. Most QC results are visualised in the report and further statistics are available within each corresponding `*_multiqc_report_data/` directory.

Results generated by MultiQC collate QC metrics from the selected structure-prediction mode(s), and the software versions for traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

### Additional intermediate outputs

Depending on the selected options, additional top-level directories may be present, for example:

- `msa/<MSA TOOL>/` (raw MSA search results such as `<SEQUENCE NAME>.a3m` and AlphaFold3-format JSON files; published by the `colabfold_search` tool)

### `--save_intermediates`

Without this flag the inference work directories are pruned aggressively: only the top-ranked model's data (and the a3m MSAs) survive, since multiple seeds and diffusion rollouts write one structure and scores file per rank and nothing downstream consumes beyond rank 1. With `--save_intermediates` enabled, the unpruned raw intermediate files are published under `raw/` instead (flat, sample-prefixed names that carry the mode and MSA-source tokens).

Examples include:

- `raw/` for every selected ColabFold2 mode (scores JSONs, ranked structures and the a3m MSAs of each batch)

These raw outputs are intended for advanced debugging, reproducibility and method-specific downstream analyses. For detailed, canonical tool-specific native output specifications, see:

- [AlphaFold2](https://github.com/google-deepmind/alphafold?tab=readme-ov-file#alphafold-output)
- [AlphaFold3](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md)
- [ColabFold](https://www.ebi.ac.uk/training/online/courses/alphafold/advanced-modeling-and-applications-of-predicted-protein-structures/customising-alphafold-structure-predictions/outputs-from-colabfold/)
