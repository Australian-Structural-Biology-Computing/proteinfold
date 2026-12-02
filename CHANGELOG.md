# nf-core/proteinfold: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.1.0dev - Ligand selections snap to the full ligand: a PAE click or drag that ends partway into a multi-token ligand (ligand atoms scored as separate tokens) covers the ligand's whole token span, both in the selection bands drawn on the axes and in the drag preview, matching what single-token ligands always did. Polymer tokens are unaffected.

- The segmented toggles (matrix colouring and structure colouring) mark the selected tab with a dark pill and white text - the previous light-grey highlight was too subtle against the white container to read as a selection.

- The chainwise score blocks on the PAE matrix label themselves legibly: the value's text colour is chosen by the block fill's luminance (dark text on the light end of the score ramp, white on the dark end), and a value is only painted when the block can hold it - small blocks such as the fixed-width ligand lanes no longer overflow; their score is reported by the hover tooltip instead.

- [unreleased<!-- TODO nf-core: replace with date on release -->]

### Changed

- Per-sequence metrics are no longer written as one small TSV per metric per sequence. All metrics (pLDDT, PAE, pTM, ipTM, ipSAE, chain-wise scores, MSA depth/length) are packed into two files per inference batch: `*_colabfold2_metrics.jsonl.gz` (scalars, JSON Lines) and `*_colabfold2_metrics.npz` (pLDDT vectors and PAE matrices). Every consumer (MultiQC, HTML reports, ModelCIF assembly) reads the packed stores natively, so per-sample metric TSVs - and the integer-encoded `_msa.tsv` duplicate of the a3m - are no longer produced. At whole-genome scale this reduces the output file count by three orders of magnitude. The stores are published under `metrics/` for every run (two files per inference batch, named after the batch's first sample and carrying the mode and MSA-source tokens); they were previously withheld unless `--save_intermediates` was set, leaving a run without any machine-readable metric files.
- Structure prediction runs as a single batched process (`COLABFOLD2_INFERENCE_BATCH`); `--inference_batch_size 1` reproduces the previous per-sample behaviour. Batching now also works with `--use_msa_server`: every sample is converted to a per-sample single-query FASTA first, so colabfold_batch's directory input never sees a multi-record FASTA (which it would fold as its first record only).
- Reports and ModelCIF assembly run as batched tasks (`--report_batch_size`, default `-1`); published report/ModelCIF files are unchanged.
- The integer-encoded MSA TSV is replaced by the raw a3m file (consumed by the report and ModelCIF stages).
- The inference task aggressively prunes its work directory (unless `--save_intermediates` is set): everything beyond the top-ranked model is deleted right after prediction -- multiple seeds and diffusion rollouts write one structure, scores file and (when requested) confidences/logits/representations per rank, and nothing downstream consumes beyond rank 1 -- and the per-rank scores JSONs and MSA staging copies are removed once the packed metric stores are written. The search task drops its concatenated query once the results exist. Task directories also suppress `__pycache__` writes.

### Fixed

- The structure viewer gains an `Entity` colouring mode next to `pLDDT | Chain`: chains declared as copies of one AlphaFold3 entity (an `id` list on the input's entity, proteins and ligands alike) share one colour, with a legend chip per entity labelled e.g. `A+C`, so the copies of a subunit read as one thing in the viewer the way they do in the MSA coverage. The toggle only appears when some entity actually groups several chains, and runs without declared ids (FASTA or a3m inputs) keep the chain colouring.
- The MSA coverage plot only spanned one copy of each entity for inputs that declare copies through AlphaFold3 entity `id` lists (e.g. a heterotetramer declared as two entities with `id: ["A", "C"]` and `["B", "D"]` - the plot covered A+B while the structure has four chains, and the coverage silently unlinked from the PAE and the structure): extract_metrics.py now keeps the MSA TSV collapsed to one span per entity (the true merged depth, which also makes the MultiQC `msa_depth` metric per-entity again) and records the per-copy display layout in a `#spans` header after verifying every entity copy against a predicted chain id. The report computes sequence identity and the row ordering on the collapsed per-entity rows and only then splits the copies out column-wise, so all copies of a subunit render identically row for row and inherit the same identity colour instead of being diluted and sorted independently per copy; the same collapsed form is produced for ColabFold a3m files, whose `#lengths\tcardinalities` header previously went unread. When a copy cannot be matched to a predicted chain the layout is omitted and the viewer leaves the coverage unlinked rather than misaligned. The matrix parsing is also vectorised over numpy - the earlier per-cell Python loops held matrices of this size several times over in object memory.
- Shift-additive selection in the sequence panel now also supports shift-deselect: with Shift held, clicking or dragging a range that is already fully selected removes it from the current selection (the drag preview shows the resulting selection), while anything not fully selected is added as before. A selection that becomes empty clears entirely.
- The `COLABFOLD2_INFERENCE_BATCH` task script could not execute outside stub runs: the indented `COLABFOLD2_BATCH_IDS` heredoc terminator never closed the heredoc and the embedded `python3 - <<'PY'` block rendered with a leading indent. The ids file is now written with `printf` and the script template is written at column 0.
- AlphaFold3 JSON inputs could not run the ColabFold (MMseqs2) MSA search: the batch search task concatenated its inputs into an `id,sequence` query CSV while JSON-origin samples supplied a FASTA, so `colabfold_search` aborted on its column assertion. All MSA search inputs are now colon-delimited FASTA — `multifasta_to_csv` is replaced by `multifasta_to_colabfold_fasta` (one `>sample_id` record with colon-joined chains, matching the JSON extraction), the AF3 JSON extractor keeps emitting that FASTA, and the batch search concatenates plain FASTA.
- The HTML report is redesigned after the SBP portal prediction report and now presents a single prediction per method: only the top-ranked structure is embedded (additional ranked models are no longer aligned or embedded), shown in a Molstar viewer (which displays ligands, ions, nucleic acids and waters alongside the polymer, with the AlphaFold pLDDT colour scheme read from the B-factor column) beside the interactive PAE matrix, with the MSA sequence-coverage plot and the chainwise ipTM/ipSAE matrices underneath. The nf-core page chrome, the per-model carousel and the per-residue pLDDT line plot are gone; the run header is a compact confidence-score banner (average pLDDT, ipTM, ipSAE).
- The PAE matrix and MSA coverage are interactive and cross-linked with the 3D view: drag-selecting a block in the PAE matrix (or a position range in the MSA) highlights the corresponding residues in the structure, clicking a residue in the structure highlights it in both plots. Hover tooltips report PAE values in Ångströms and MSA identity/coverage. PAE and MSA data are embedded as quantised base64 arrays; matrix axes carry chain-segment and residue-number annotations, and cross-highlighting degrades gracefully (with a visible warning) when matrix dimensions do not match the parsed residue list, e.g. when ligand atoms are scored as separate PAE tokens. The per-model `*_LDDT.html` output is discontinued; the static `*_seq_coverage.png` is still produced alongside the interactive report.
- The MSA coverage plot is rasterised with nearest-neighbour sampling at each pixel centre, matching the legacy static plot's interpolation: every covered cell of a row holds that row's identity, so each row renders as one consistent colour band with crisp white dots for gaps. The previous area-average rasterisation blended the sequences overlapping each pixel (rows are thinner than a pixel in deep alignments) and diluted gaps into coloured speckle.
- The MSA coverage matrix is embedded losslessly but 8x smaller: since every covered cell's value is exactly its row's identity-to-query, the payload now carries the per-row identities plus a 1-bit coverage mask (packed bits, row-major) instead of a full quantised byte per cell, and the viewer reconstructs the identical byte matrix on load. Verified bit-exact against the previous encoding and pixel-identical in the rendered plot. A legacy-consistency audit also surfaced one deviation the mask makes fixable: cells covered by a sequence whose identity quantises to zero (below ~0.4%) previously collapsed into the white gap colour, while the legacy static plot coloured every covered cell with rainbow_r(identity); covered cells now reconstruct to at least the lowest colour step, which also makes the coverage overlay count raw non-gaps exactly like the legacy plot.
- Fixed the chain separator lines on the MSA coverage plot extending below the plot: the helper stretched vertical lines by the plot width, which equals the plot height only on the square PAE matrix; the rectangle is now passed explicitly. The MSA coverage plot also no longer subsamples deep alignments to 1,024 rows - every sequence is embedded and the viewer resamples the full matrix into the plot area with the same area-average rasterisation used by the PAE heatmap (the previous one-pixel-per-cell offscreen canvas would have been prohibitively large for deep MSAs).
- The custom floating action buttons over the structure viewer (reset view, download structure) were removed; Molstar's own toolbar and context menus provide the same actions, so the viewer now uses only its built-in controls.
- The top-of-report scores banner no longer shows a scalar ipSAE value: unlike pLDDT and ipTM, ipSAE is not meaningful as a single overall number, so it is only reported chainwise (the chainwise ipSAE matrix and the ipSAE colouring of the PAE matrix are unchanged).
- The PAE matrix is no longer treated as unlinked when ligand atoms are scored as separate tokens: extract_metrics.py now writes the prediction output's per-token chain ids into the PAE TSV as a `# token_chains` header, and the report maps every token onto its structure residue (1:1 for polymer chains, all tokens of a single-residue ligand chain onto that residue, by atom count for multi-residue ligand chains). The matrix keeps its native token space with correct chain boundaries - ligand chains appear as their own fixed-width lanes at the right positions - and cross-highlighting with the structure, MSA and sequence works again for such reports.
  structure-derived ligand lanes, widened lanes and chain-boundary lines are now only drawn on the PAE axes when the matrix is aligned with the residue list - a mismatched matrix (ligands contribute one PAE token per atom, so the token count exceeds the residue count) previously placed the ligand lanes and rose bands at arbitrary protein tokens. Ligand runs also split on chain id, so two adjacent single-residue ligand chains no longer merge into one lane. The rose lane overpaint is gone: ligand chains are now coloured by their chain id everywhere the other chains are (axis bands, legend chips and the structure), with the fixed-width lanes and chain labels still marking them.
- The PAE colour scale was inverted: 0 Å is now the dark end of the green ramp and PAE_MAX the light end, matching the AlphaFold colour convention (the interactive report had it backwards relative to the original plot).
- New sequence panel between the structure/PAE row and the lower plots: each chain renders as a one-letter sequence on its shared chain colour (ligand segments keep their residue names, coloured by their chain id like every other chain), laid out as a numbered grid whose row length adapts to the panel width but snaps to a multiple of ten, so row gutters land on predictable numbers (100 residues per row at full desktop width; re-flowing on resize; rows break at chain boundaries). Residue characters are neutral - the chain identity lives only in a coloured chip on a heading line above each chain (an inline chip read like an extra residue character and shifted the perceived numbering) - and every row carries its first residue number as a gutter. It is wired into the selection hub in both directions - clicking a residue or dragging a range highlights it in the structure viewer, the PAE matrix and the MSA coverage plot (holding Shift adds the clicked residue or range to the existing selection instead of replacing it - the same additive modifier works in the PAE matrix, where a Shift drag or click unions the new row/column range or residue pair with the current selection, in the ipSAE/ipTM chain-block colourings, where Shift-click adds a chain block, and in the MSA coverage plot), and any selection made in those views highlights the corresponding residues in the sequence, drawn as a continuous band under the covered residues (split per row) instead of rings around individual characters, keeping the letters readable. A Hide/Show toggle in the section header collapses the panel (selections elsewhere keep working while it is hidden).
- Plot refinements: black separator lines mark the chain boundaries across both the PAE matrix and the MSA coverage plot (aligned with the chain colour bands; a chain id split by an interleaved ligand gets no line); the matrix mode toggle is now ordered `PAE | ipTM | ipSAE`; and the MSA coverage plot was brought closer to the previous static coverage image - it now uses matplotlib's exact `rainbow_r` colour scale (the interactive version had the hue direction inverted, showing the query in red instead of violet) and orders the rows with the most similar sequences at the top like the original plot (they were drawn bottom-up, and the y-axis labels disagreed with the image).
- In the ipSAE/ipTM colourings a click on a chain-pair block now selects whole chains: the diagonal selects the clicked chain and an off-diagonal block selects both chains of the pair (previously a click selected only the single residue under the cursor, which was rarely useful when the matrix is drawn as chain blocks). Clicking the same block again toggles the selection off, and clicks in the PAE colouring keep the single-residue behaviour.
- The PAE heatmap no longer looks smeared or distorted. It was previously rendered by warping the token-space image into the non-uniform lanes with two `drawImage` passes; because lane edges land on fractional canvas coordinates, the browser blended neighbouring tokens at every lane edge and the fractional-size blit resampled the result again, visibly smearing the matrix (most reports have more tokens than plot pixels, so lanes are narrower than a pixel). The heatmap is now rasterised directly from the embedded PAE values: each plot pixel area-averages every token whose lane overlaps it (a proper box-filter downscale that also replicates cleanly when a lane spans several pixels), and the result is blitted at native size. A pixel-level test confirms the rendered canvas matches an independent area-average reference exactly. Those colourings are click-only: dragging across blocks selects nothing (a pointer wiggle inside the pressed block still counts as a click). The selection persists across colouring switches - the structure, MSA and sequence keep their highlights - but the PAE matrix draws residue-level bands only in the PAE colouring, re-applying the current selection's highlight when the PAE colouring is shown again - with the same row/column split it had before the switch, so an off-diagonal block selection does not visually gain the mirrored block. Selections made in other views (for example an MSA drag range) are likewise not drawn as residue-level bands on the score-block matrix; the matrix only shows bands for its own chain-block clicks, and drops them as soon as the selection moves elsewhere.
- PAE matrix refinements: ligand/cofactor tokens get fixed-width lanes on both PAE axes (marked with a rose band) so small molecules stay visible and selectable next to the per-residue polymer lanes; drag selections that span two chain blocks now select both the aligned (row) and the scored (column) block (previously only the row block was selected); and when chainwise ipSAE/ipTM values are available a `PAE | ipSAE | ipTM` toggle recolours each chain-pair block of the matrix with its interface score, replacing the fallback chainwise tables whenever a PAE matrix is present. The score value is printed on each reported block, and PAE selections now draw the aligned block as a horizontal band crossing a vertical band for the scored block (previously both rendered as vertical stripes). The PAE matrix is now drawn in the standard orientation with the first token in the top-left corner (the y axis previously mirrored the chain order relative to the x axis), and the fixed-width ligand lanes apply to both matrix axes (previously only the horizontal axis). A `pLDDT | Chain` toggle above the viewer switches the structure colouring between the pLDDT bins and chain colouring in which every atom stays within its chain's colour family: carbons take the chain colour itself while every other atom keeps its default CPK element colour; ligand chains are treated identically, including Molstar's click-to-focus view of a residue (the focus ball-and-stick visuals previously kept Molstar's default element-symbol colouring regardless of the active colour mode, so a clicked residue briefly appeared in global CPK colours; they now follow the pLDDT/chain toggle). Chains are coloured by order of first appearance from one shared palette used by the viewer, the horizontal chain legend chips and the PAE/MSA axis bands (rose stays reserved for the ligand lanes). This also fixes the ligand rows silently drifting out of alignment with their lane labels near the matrix edge: the lane-warped heatmap canvas was token-sized on the row axis, so the warped rows were clipped and the final blit stretched the remainder (the rose ligand bands are now also drawn after the chain bands on both axes so the chain colour no longer covers them).

### Unified pipeline restructuring

- Added `--analysis_batch_size` (default `-1`): the downstream analysis now batches too. Report generation runs one task per batch of samples within a public mode (each sample rendered in turn by the same generator), and MultiQC content preparation chunks each mode's metrics by the same size -- split modes emit per-chunk section ids so MultiQC keeps the chunks apart, while unsplit modes keep the single-section output.
- Added inference batching (`--inference_batch_size`): several samples share one `colabfold_batch` task so the model weights are loaded once per batch, mirroring `--msa_batch_size` semantics (`-1` runs all inputs in one batch). Batched outputs are split back per sample before reporting and are published flat under the selected mode token. Batching requires one query per samplesheet row and also supports `--use_msa_server`. A single batched inference path serves every batch size: `--inference_batch_size 1` (the default) runs one sample per task through the same process instead of falling back to a separate per-sample module, which is removed.
- colabfold_batch job names are now pinned to the sample id for AlphaFold3 JSON inputs, so output naming no longer depends on the job name embedded in the input JSON.
- Replaced the per-mode workflow dispatch (`alphafold2`, `alphafold3`, `colabfold`, `esmfold`, `boltz` and the ColabFold2 submodes) with a single unified workflow (`workflows/proteinfold.nf`). All structure prediction now runs through the ColabFold2 backends selected with `--mode`.
- Added `--msa_tool` to choose the MSA generation module: `colabfold_search` (local MMseqs2, default), `alphafold2_msa` (AlphaFold2 jackhmmer data pipeline) or `alphafold3_msa` (AlphaFold3 data pipeline); `--use_msa_server` delegates the search to the ColabFold MSA server as before.
- Added the `AF2_MSA_TO_COLABFOLD_JSON` adaptor: converts AlphaFold2 pipeline MSAs (including the species-based paired-MSA logic ported from `pipeline_multimer`) into the AlphaFold3-format input JSON consumed by ColabFold2, transparently handling zstd-compressed Stockholm alignments.
- Added the `VALIDATE_ALPHAFOLD3_MSA_JSON` pass-through for AlphaFold3 data-pipeline MSAs.
- AlphaFold3 JSON inputs are now supported by every local MSA tool: protein chains are extracted for MSA generation and the original JSON (PTMs, ligands, RNA, etc.) is repopulated with the generated MSAs via `merge_alphafold3_msa` (`ALPHAFOLD3_JSON_TO_AF2_FASTA` for `alphafold2_msa`).
- Restored MSA cache lookups (`msa_cache`) and MMseqs MSA batching (`--msa_batch_size`) in the unified pipeline; cache hits now return the cached AlphaFold3-format MSA JSON directly. A single batched search path serves every batch size: `--msa_batch_size 1` (the default) runs one sample per task through the same batch process instead of falling back to a separate per-sample module, which is removed.
- Fixed multimer FASTA samples being searched as separate monomers in the ColabFold2 path: multi-chain FASTAs are colon-joined into a single complex query (`multifasta_to_csv`) before the search, matching the JSON extraction and enabling species pairing.
- Removed the standalone AlphaFold2, AlphaFold3, ColabFold, ESMFold and Boltz workflows, their parameters, test profiles and usage documentation; the AlphaFold2/AlphaFold3 database-preparation subworkflows remain and now serve the `--msa_tool alphafold2_msa`/`alphafold3_msa` MSA-generation paths. ColabFold2 remains the only prediction path.
- Removed dead leftovers from the deleted workflows: `workflows/colabfold2.nf`, the Boltz/ColabFold/ESMFold DB-preparation subworkflows, the `fasta_to_boltz`, `msa_manager` and `mmcif_to_pdb` helper scripts, and the unused `alphafold2_model_preset`, `colabfold_use_amber`, `colabfold_use_gpu_relax`, `colabfold_use_templates` and `colabfold_alphafold2_params_*` parameters. The outdated per-mode contribution guide (`docs/usage/HOWTO_CONTRIBUTE_NEW_MODES.md`) was replaced by a short pointer in the README.
- Removed the multi-mode comparison machinery that the single workflow made unreachable: `COMPARE_STRUCTURES` (`generate_comparison_report.py`), `assets/comparison_template.html`, the `NO_FILE` placeholder files and the `requested_modes_size` plumbing.
- Trimmed `extract_metrics.py` of readers orphaned by the deleted per-mode workflows (AlphaFold2 `features.pkl`, Boltz CSV/NPZ, standalone AlphaFold3 JSON, per-chain FASTA A3M): 761 -> 344 lines.
- Re-wired ModelCIF assembly into the unified workflow: the per-mode `modelcifInput` call sites lost in the restructuring are replaced by a single call fed from the unified workflow outputs, so `--write_modelcif` produces ModelCIF for every backend (the old per-mode wiring never covered the ColabFold2 backends). Restored the `DUMMY_MSA.tsv`, `DUMMY_IPTM.tsv` and `NO_FILE` fixtures the feature and its tests consume. ModelCIF assembly is skipped in stub runs, whose placeholder metrics cannot be assembled into a valid ModelCIF.
- Multiple ColabFold2 backends can now run in one invocation: `--mode` accepts a comma-delimited list (e.g. `alphafold3,alphafold2`). Every requested mode folds the shared MSA inputs and publishes under its own results subdirectory (`<mode>/...`, `reports/<mode>/...`), with per-mode report, ModelCIF and MultiQC content grouping; MultiQC runs once over all modes. Samples whose input cannot serve a backend are skipped by that backend with a warning instead of failing the run — the AlphaFold2 backends skip samples carrying non-protein entities (they would otherwise fold a truncated protein-only complex), while the AlphaFold3-open backends fold them in full.
- Re-added AlphaFold2 structure prediction through the ColabFold2 module: `--mode alphafold2` (colabfold_batch selects `alphafold2_ptm` or `alphafold2_multimer_v3` per query). The new `ALPHAFOLD3_JSON_TO_COLABFOLD_A3M` adaptor converts the generated MSA JSON into ColabFold a3m queries, inference emits PDB structures for these backends, and `prepare_colabfold2_dbs` downloads the ColabFold AF2 parameter sets (`int8` precision is rejected for them).

- AlphaFold2 parameter sets are now discovered in the implicit `<colabfold_db>/colabfold2_models` cache via ColabFold's own success markers (`download_finished.txt`, `download_complexes_multimer_v3_finished.txt`), so already-downloaded AlphaFold2 weights are reused instead of being re-downloaded per run; previously only `--colabfold2_params_path` was consulted for them. Downloaded model weights are no longer published into the run outputs (they are multi-gigabyte intermediates that inference stages from the task work directory).
- The ColabFold query conversion and the MSA cache lookup are one task now: `TO_COLABFOLD_FASTA` converts the sample and consults `--msa_cache_dir` in the same container start, emitting the query plus the lookup verdict, and the search flow branches on it -- only cache misses reach MMseqs, hits go straight to the cached AF3-format MSA JSON. One task per sample disappears from every run. The standalone `MSA_CACHE_LOOKUP` module is retired.
- The ColabFold query converters are one module now: `TO_COLABFOLD_FASTA` accepts either a multi-record FASTA or an AlphaFold3 JSON (replacing `MULTIFASTA_TO_COLABFOLD_FASTA` and `ALPHAFOLD3_JSON_TO_COLABFOLD_FASTA`) and colon-joins either into the single-query FASTA the MMseqs2 search expects. Its input is staged into its own directory, so a FASTA input named after the sample can no longer collide with (or be clobbered by) the `<id>.fasta` output.
- Fixed two defects in the `alphafold2_msa` adaptor path: `AF2_MSA_TO_COLABFOLD_JSON` now stages the raw MSA directory under the name its script references (`raw_dir`), and its Stockholm reader decompresses the pipeline's `.zst` alignment outputs with the `zstandard` module (which the colabfold image ships) instead of shelling out to the absent `zstd` CLI.
- Fixed the implicit weights-cache discovery in `--db` so complete caches are reused instead of re-downloaded on every run: the AlphaFold2 gate checked for `alphafold_params*` npz files while colabfold's downloader writes the AlphaFold tar's `params_model_*.npz`, and the AlphaFold3 success-marker names ignored the blob revisions the runtime embeds for `esmfold2*` and `rosettafold3` (`_r1`). The shared database's `rosettafold3` weights were refreshed so their marker carries the current revision.
- The colabfold runtime moves to the af3-preview tip (`38683c2`, colabfold-kernels 0.10, alphafold-colabfold 2.3.28, alphafold3-colabfold 3.1.20) and one image (`ghcr.io/tlitfin/proteinfold_colabfold:af3-preview-38683c2`) now serves both the MSA search and the inference -- and the AF2-MSA adaptor and ColabFold2 database preparation, which move off the retired `e9e8bd0` build: the image builds MMseqs2 from the pipeline's MMseqs2 fork alongside colabfold, so the search processes run the same experimental colabfold version as the prediction step and its `colabfold_search --af3-json` pairing generates the `pairedMsa` data correctly. The old `proteinfold_mmseqs_colabfoldsearch` image (an older colabfold whose pairing was broken) is retired. MSA caches populated by the previous images need `--msa_cache_tool_id` bumped (or `--msa_cache_dir` cleared) to avoid stale hits.
- Added `--colabfold2_compile_cache`: a persistent compiled-kernel cache directory shared across tasks and runs, so JIT compilation is paid once per machine. It is passed to `colabfold_batch` as `--compile-cache` (ColabFold's native executable cache for AlphaFold2 and AlphaFold3 with compatible kernels) and exported as `JAX_COMPILATION_CACHE_DIR` for JAX's separate persistent compilation cache. Automatic binds support Docker, Podman, Singularity and Apptainer; other container engines are rejected when caching is enabled.
- Added the `colabfold_batch_af3_chainwise.py` wrapper: the af3-preview colabfold backend computes chain-level confidence data during inference but leaves it out of the scores JSON, so the wrapper patches `colabfold.alphafold3.predict.scores_of` to surface the AF3 confidence head's chain-pair ipTM (one entry per unordered pair, as the AlphaFold2 path reports them) and per-chain pTM under the same keys the AlphaFold2 `--calc-extra-ptm` path uses, and to run colabfold's native `get_interface_scores` (ipSAE, pDockQ, pDockQ2) over the AF3 tokens -- the same machinery the AlphaFold2 backends already run natively. All inference tasks call the wrapper, which is a no-op for the AlphaFold2 backends and for models without a chain summary.
- The two per-pair chainwise TSVs (`<id>_chainwise_iptm.tsv` and `<id>_chainwise_ipsae.tsv`) are merged into a single `<id>_chainwise.tsv`: the on-diagonal `A:A` rows carry the per-chain pTM and the off-diagonal rows the pairwise interface ipTM, one entry per unordered chain pair. The values are program-native for every mode -- AlphaFold3-family from the confidence-head summary, AlphaFold2 from `--calc-extra-ptm` -- read from the scores JSON instead of being derived. The bundled `ipsae.py` derivation (which also produced the per-rank global ipSAE) is removed: the global ipSAE column and the per-pair chainwise ipSAE matrix (asymmetric, both orientations, republished as `<id>_chainwise_ipsae.tsv`) now come from colabfold's native per-chain-pair ipSAE dict, and the derived monomer iPTM fallback is gone (monomers have no interface). The HTML report keeps both the Chainwise iPTM matrix (the diagonal note documents the pTM entries) and the Chainwise ipSAE matrix, and `populate_modelcif.py` feeds its per-chain pTM `Feature` metrics plus the `ChainIPSAE` `FeaturePairwise` metrics from the two chainwise files.
- Renamed the default ModelCIF metadata asset to `assets/modelcif_software_details.yml` (it is not a placeholder: it is the software/protocol metadata `populate_modelcif.py` requires) and fixed the `--modelcif_software_details` override, which the unified workflow ignored (the asset was hardcoded). Its per-mode `programs` map and `populate_modelcif.py`'s fallback table now cover the current `--mode` tokens instead of the retired per-mode workflow names, and the dead `modelcif_software_details` pass-through into the post-processing subworkflow is gone.
- Removed the unreachable metric-placeholder fixtures: every backend emits the PAE/PTM/IPTM metrics, so the `DUMMY_PAE/PTM/IPTM.tsv` substitution in `modelcifInput` (and the fixtures themselves) is gone, leaving plain joins; the ESMFold2 language-model variants remain the one source that can lack an MSA, still handled by the zero-size MSA TSV convention that flags `missing_metrics`. The test-only `DUMMY_MSA.tsv`, `DUMMY_PAE.tsv`, `DUMMY_PTM.tsv`, `DUMMY_IPTM.tsv` and `NO_FILE` fixtures moved from `assets/` to `tests/fixtures/`, and `generate_report.py` drops its `NO_FILE` sentinel defaults in favour of plain absence/zero-size checks.
- Removed the optional Foldseek structural-similarity search (`--skip_foldseek`, `--foldseek_db`, `--foldseek_db_path` and `--foldseek_easysearch_arg`, the `foldseek_easysearch` outputs and the `foldseek/easysearch` module installation) from the unified pipeline.
- Flattened the output directory layout: result files carry a short mode tag (`af2`, `af3`, `bz2`, `chai1`, `esm2`, `if2`, `odde`, `of3`, `ob0`, `px2`, `rf3`) and a short MSA-source tag (`mmseqs`, `af2msa`, `af3msa`, `server`, `byo`) instead of living in per-mode directories — `top_ranked_structures/<id>_<mode>.{cif,pdb}`, `metrics/<id>_<mode>_<metric>.tsv`, `reports/<id>_<mode>_report.html`, `modelcif/<id>_<mode>.mmcif`. MSA results carry an MSA-tool shorthand (`mmseqs`, `af2msa`, `af3msa`) directly under `msa/` (e.g. `<id>_mmseqs.json`), and `--save_intermediates` publishes a flat `raw/`. This also fixes MultiQC general-stats rows colliding across modes when several backends fold the same sample (rows are now `<id>_<mode>_<msa>`).
- Consolidated the stub pipeline tests: one multi-mode run covers all eleven backends (per-backend dispatch, output directories, reports and MultiQC contents, and the AlphaFold2 skip for non-protein entities), a single test covers the `--esmfold2_model` selection, and every other pipeline test that includes an inference step runs the default `opendde` mode. The stub and scientific test suites, their profiles (`test_proteinfold`, `test_full_proteinfold`) and fixtures are named after the pipeline, and the combined MultiQC report is published as `proteinfold_multiqc_report.html`.
- The default `--mode` is now `opendde` instead of `alphafold3`, because the AlphaFold3 weights carry usage restrictions; `alphafold3` remains fully selectable, and the commercial-purpose warning still appears only when it is requested.

### Enhancements & fixes

- [[PR #573](https://github.com/nf-core/proteinfold/pull/573)] - Adds affiliations for UNSW Structural Biology Facility (SBF).
- [[PR #588](https://github.com/nf-core/proteinfold/pulls/588)] - Add `--random_seed` for AF2, Boltz, and ColabFold, removing and replacing `--alphafold2_random_seed`.
- [[PR #592](https://github.com/nf-core/proteinfold/pull/592)] - Add iPTM and ipSAE TSV/report outputs, display chainwise interface scores in HTML reports.
- [[PR #597](https://github.com/nf-core/proteinfold/pull/597)] - Update pipeline template to [nf-core/tools 4.0.2](https://github.com/nf-core/tools/releases/tag/4.0.2).
- [[#598](https://github.com/nf-core/proteinfold/issues/598)] - Remove workflow JSON generation.
- [[#600](https://github.com/nf-core/proteinfold/issues/600)] - Fix multiqc reports publication and centralize the config in `modules.config`.
- [[#602](https://github.com/nf-core/proteinfold/issues/602)] - Fix file name collision when staging ColabFold databases to the same directory in `MMSEQS_COLABFOLDSEARCH`.
- [[#603](https://github.com/nf-core/proteinfold/issues/603)] - Allow AlphaFold3 JSON files as direct samplesheet input, bypassing `FASTA_TO_ALPHAFOLD3_JSON`.
- [[#607](https://github.com/nf-core/proteinfold/pull/607)] - Fix Nextflow 26.04.1 warnings when using glob patterns in `file()`, update nf-schema to `2.7.2` to fix type casting and other small fixes.
- [[#577](https://github.com/nf-core/proteinfold/issues/577)] - Separate in two independent processes alphafold3 data pipeline and inference steps.
- [[#620](https://github.com/nf-core/proteinfold/pull/620)] - Update `fix_obsolete.py` to avoid infinite loop.
- [[#586](https://github.com/nf-core/proteinfold/pull/586)] - Allow local msa for Boltz with non-protein entities.
- [[#618](https://github.com/nf-core/proteinfold/pull/618)] - Resolve boltz `ext.args` in closure.
- [[PR #626](https://github.com/nf-core/proteinfold/pull/618)] - Move scientific validation tests and BioPython setup to manual workflow.
- [[#619](https://github.com/nf-core/proteinfold/issues/619)] - Fix `extract_metrics.py` shebang to use `python3` for compatibility with minimal containers.
- [[#209](https://github.com/nf-core/proteinfold/issues/209)] - Prevent ColabFold template runs unless `--use_msa_server` is enabled.
- [[#456](https://github.com/nf-core/proteinfold/issues/456)] - Derive ranked metric ordering from structure filenames when generating TSV outputs.
- [[#489](https://github.com/nf-core/proteinfold/issues/489)] - Specified Boltz output paths on `boltz_results_<sample_id>/`.
- [[#576](https://github.com/nf-core/proteinfold/issues/576)] - Preserve native metric rank numbering and sort rank-derived outputs numerically.
- [[PR #633](https://github.com/nf-core/proteinfold/pull/633)] - Fix comparison reports with esmfold for multirow samplesheets.
- [[PR #634](https://github.com/nf-core/proteinfold/pull/634)] - Add support for outputs in cif format.
- [[#580](https://github.com/nf-core/proteinfold/issues/580)], [[#579](https://github.com/nf-core/proteinfold/issues/579)], [[#584](https://github.com/nf-core/proteinfold/issues/584)], [[#588](https://github.com/nf-core/proteinfold/issues/588)], [[#590](https://github.com/nf-core/proteinfold/issues/590)] - `ASSEMBLE_MODELCIF` (not yet wired into workflows): `populate_modelcif.py` gained `--plddt-scale` (PLDDT/PLDDT01/PLDDTAllAtom/PLDDTAllAtom01), strict `rank_X` validation in pLDDT TSVs, per-model and shared random-seed reporting (`--seed` TSV/int, filename inference), `--container_image` (`task.container`) and per-program model parameters (`uses_templates`, `has_recycling`) plus `--param KEY=VALUE` overrides as modelCIF `SoftwareParameter`s, and an optional `TemplateSearchStep` ahead of the coevolution MSA.
- [[PR #636](https://github.com/nf-core/proteinfold/pull/636)] - Resolve alphafold2 `ext.args` in closure.
- [[#365](https://github.com/nf-core/proteinfold/issues/365)] - Run nf-tests with module containers so captured versions match.
- [[PR #640](https://github.com/nf-core/proteinfold/pull/640)] - Fix ro-crate with correct path to the metro map file.
- [[PR #631](https://github.com/nf-core/proteinfold/pull/631)] - Add module tests for Boltz input conversion, MSA splitting, and ColabFold MMseqs search.
- [[PR #632](https://github.com/nf-core/proteinfold/pull/632)] - Add GPU actions workflow and RUN_BOLTZ module test.
- [[PR #641](https://github.com/nf-core/proteinfold/pull/641)] - Stabilise GPU nf-test snapshots and set a deterministic test random seed.
- [[PR #644](https://github.com/nf-core/proteinfold/pull/644)] - Update pipeline template to [nf-core/tools 4.0.3](https://github.com/nf-core/tools/releases/tag/4.0.3).
- [[PR #645](https://github.com/nf-core/proteinfold/pull/645)] - Update image version for alphafold3 modules and `colabfold_batch`.
- [[PR #647](https://github.com/nf-core/proteinfold/pull/647)] - Fix missing X character in AF3 and Boltz fasta processing.
- [[PR #656](https://github.com/nf-core/proteinfold/pull/656)] - Fix GPU profile activation, AlphaFold3 metric and Rfam database paths, and module test-data parameter validation.
- [[PR #648](https://github.com/nf-core/proteinfold/pull/648)] - Update ColabFold to v1.6.3 in the COLABFOLD_BATCH image.
- [[PR #51](https://github.com/Australian-Structural-Biology-Computing/proteinfold/pull/51)] - Remove the deprecated AlphaFold2 standard mode; AlphaFold2 now always runs separate MSA generation and prediction steps.
- [[PR #52](https://github.com/Australian-Structural-Biology-Computing/proteinfold/pull/52)] - Add modular CPU, GPU, and per-mode scientific nf-tests with deterministic fixtures and independently runnable stages.
- [[PR #59](https://github.com/Australian-Structural-Biology-Computing/proteinfold/pull/59)] - Add batching for local ColabFold MMseqs2 searches with `--msa_batch_size`.
- [[PR #60](https://github.com/Australian-Structural-Biology-Computing/proteinfold/pull/60)] - Add optional samplesheet A3M input for ColabFold, bypassing MSA generation for supplied samples.
- [[PR #71](https://github.com/Australian-Structural-Biology-Computing/proteinfold/pull/71)] - Update and replace the CBCRG AlphaFold2 fork with upstream (DeepMind) AlphaFold2.
- [[PR #73](https://github.com/Australian-Structural-Biology-Computing/proteinfold/pull/73)] - Add ColabFold2 prediction modes, including ESMFold2 model selection.

| Old parameter              | New parameter   |
| -------------------------- | --------------- |
| `--alphafold2_random_seed` | `--random_seed` |

> **NB:** Parameter has been **updated** if both old and new parameter information is present.
> **NB:** Parameter has been **added** if just the new parameter information is present.
> **NB:** Parameter has been **removed** if parameter information is present only for the old parameter.

## [[2.0.0](https://github.com/nf-core/proteinfold/releases/tag/2.0.0)] - 2026-03-27

### Enhancements & fixes

- [[#177](https://github.com/nf-core/proteinfold/issues/177)] - Fix typo in some instances of model preset `alphafold2_ptm`.
- [[PR #178](https://github.com/nf-core/proteinfold/pull/178)] - Enable running multiple modes in parallel.
- [[#179](https://github.com/nf-core/proteinfold/issues/179)] - Produce an interactive html report for the predicted structures.
- [[#180](https://github.com/nf-core/proteinfold/issues/180)] - Implement Foldseek.
- [[#188](https://github.com/nf-core/proteinfold/issues/188)] - Fix colabfold image to run in gpus.
- [[PR ##205](https://github.com/nf-core/proteinfold/pull/205)] - Change input schema from `sequence,fasta` to `id,fasta`.
- [[PR #210](https://github.com/nf-core/proteinfold/pull/210)] - Moving post-processing logic to a subworkflow, change wave images pointing to oras to point to https and refactor module to match nf-core folder structure.
- [[#214](https://github.com/nf-core/proteinfold/issues/214)] - Fix colabfold image to run in cpus after [#188](https://github.com/nf-core/proteinfold/issues/188) fix.
- [[PR ##220](https://github.com/nf-core/proteinfold/pull/220)] - Add RoseTTAFold-All-Atom module.
- [[PR ##223](https://github.com/nf-core/proteinfold/pull/223)] - Add HelixFold3 module.
- [[#235](https://github.com/nf-core/proteinfold/issues/235)] - Update samplesheet to new version (switch from `sequence` column to `id`).
- [[#239](https://github.com/nf-core/proteinfold/issues/239)] - Update alphafold2 standard mode Dockerfile.
- [[#240](https://github.com/nf-core/proteinfold/issues/240)] - Separate download and input of pdb `mmcif` files and `obsolete` database.
- [[#229](https://github.com/nf-core/proteinfold/issues/229)] - Add Boltz pipeline [PR #227](https://github.com/nf-core/proteinfold/pull/227).
- [[PR #249](https://github.com/nf-core/proteinfold/pull/249)] - Update pipeline template to [nf-core/tools 3.2.0](https://github.com/nf-core/tools/releases/tag/3.2.0).
- [[PR #271](https://github.com/nf-core/proteinfold/pull/271)] - Update RFAA and HF3 dockerfiles for quicker building and reduction in image size.
- [[PR #274](https://github.com/nf-core/proteinfold/pull/274)] - Simplify run_helixfold3 module and move arguments to `modules.config`.
- [[#276](https://github.com/nf-core/proteinfold/issues/276)] - Update helixfold3 dockerfile to make it compatible with H100 gpus.
- [[#259](https://github.com/nf-core/proteinfold/issues/259)] - Fix `esmfold` docker image to make it compatible with hopper GPU architecture.
- [[#281](https://github.com/nf-core/proteinfold/issues/281)] - Fix how argument `--nv` is passed to apptainer and singularity in the config.
- [[PR #283](https://github.com/nf-core/proteinfold/pull/283)] - Fixes to meet language server requirements and update link of the helixfold3 image.
- [[PR #287](https://github.com/nf-core/proteinfold/pull/287)] - Fixes symlinking of every mmcif file causing excess I/O.
- [[#293](https://github.com/nf-core/proteinfold/issues/293)] - Add back `alphafold2_model_preset` input to the call to `run_alphafold2_pred`.
- [[PR #294](https://github.com/nf-core/proteinfold/pull/294)] - Temporary downgrade of schema for passing CI tests with Nextflow edge version.
- [[#272](https://github.com/nf-core/proteinfold/issues/272)] - Colouring scheme conforming to AlphaFold2 confidence bands in html report.
- [[PR #297](https://github.com/nf-core/proteinfold/pull/297)] - Update pipeline template to [nf-core/tools 3.2.1](https://github.com/nf-core/tools/releases/tag/3.2.1).
- [[#273](https://github.com/nf-core/proteinfold/issues/273)] - Fixes comparison report to correctly label msa coverage plots with corresponding method label.
- [[#290](https://github.com/nf-core/proteinfold/issues/290)] - Update Alphafold2 split images to make them compatible Hopper gpus.
- [[PR #302](https://github.com/nf-core/proteinfold/pull/302)] - Fix HF3 dbs and max_template_date.
- [[PR #305](https://github.com/nf-core/proteinfold/pull/305)] - Stop RFAA and HF3 symlinking scripts into workdir.
- [[PR #306](https://github.com/nf-core/proteinfold/pull/306)] - extract_output.py -> extract_metrics.py so pLDDT, MSA, PAE emitted as raw data .tsv files
- [[PR #307](https://github.com/nf-core/proteinfold/pull/307)] - Update Boltz-1 boilerplate and formatting.
- [[PR #314](https://github.com/nf-core/proteinfold/pull/314)] - Fix extract metrics for broken modules.
- [[PR #312](https://github.com/nf-core/proteinfold/pull/312)] - pTM & ipTM metrics now extracted
- [[PR #315](https://github.com/nf-core/proteinfold/pull/315)] - Add global db flag.
- [[#263](https://github.com/nf-core/proteinfold/issues/263)] - Removed broken colabfold options (`auto` and `alphafold2`)
- [[PR #316](https://github.com/nf-core/proteinfold/pull/316)] - Add process_gpu label to modules which use GPU.
- [[PR #319](https://github.com/nf-core/proteinfold/pull/319)] - Update boltz workflow to accept YAML as input.
- [[PR #322](https://github.com/nf-core/proteinfold/pull/322)] - Updates and reorganises the reference database directory structure.
- [[PR #329](https://github.com/nf-core/proteinfold/pull/329)] - Updates Boltz module to include Boltz-2.
- [[PR #332](https://github.com/nf-core/proteinfold/pull/332)] - Fix rare superposition bug in reports.
- [[PR #333](https://github.com/nf-core/proteinfold/pull/333)] - Updates the RFAA dockerfile for better versioning and smaller image size.
- [[PR #335](https://github.com/nf-core/proteinfold/pull/335)] - Update pipeline template to [nf-core/tools 3.3.1](https://github.com/nf-core/tools/releases/tag/3.3.1).
- [[PR #346](https://github.com/nf-core/proteinfold/pull/346)] - Update pipeline template to [nf-core/tools 3.3.2](https://github.com/nf-core/tools/releases/tag/3.3.2).
- [[PR #351](https://github.com/nf-core/proteinfold/pull/351)] - add chain-wise (i)pTM values and summary file for AF3-generation codes.
- [[PR #354](https://github.com/nf-core/proteinfold/pull/354)] - Update documentation with mode specific usage, capabilities.
- [[PR #355](https://github.com/nf-core/proteinfold/pull/355)] - Remove unneccesary params from Boltz and Helixfold3 modes.
- [[PR #356](https://github.com/nf-core/proteinfold/pull/356)] - Update AF2 defaults to use split mode and monomer_ptm model.
- [[PR #357](https://github.com/nf-core/proteinfold/pull/357)] - Update ColabFold module and image.
- [[PR #359](https://github.com/nf-core/proteinfold/pull/359)] - Harmonize parameters across modes.
- [[PR #360](https://github.com/nf-core/proteinfold/pull/360)] - Rename some DBs paths in the run modules so they are equal to those when DBs are downloaded.
- [[PR #362](https://github.com/nf-core/proteinfold/pull/355)] - Update boltz Dockerfile and image pinning specific version (2.0.3).
- [[#364](https://github.com/nf-core/proteinfold/issues/364)] - Move Dockerfiles to its corresponding module.
- [[PR #370](https://github.com/nf-core/proteinfold/pull/370)] - Fix extract chain metrics.
- [[#367](https://github.com/nf-core/proteinfold/issues/367)] - Boltz post-processing crashes.
- [[#368](https://github.com/nf-core/proteinfold/issues/368)] - Helixfold3 iPTM output missing when dealing with monomers make the process to fail.
- [[#369](https://github.com/nf-core/proteinfold/issues/369)] - Download all Alphafold3 DBs.
- [[PR #350](https://github.com/nf-core/proteinfold/pull/350)] - PAE of model 0 in Boltz HTML report, AlphaFold2 to pass the build system
- [[PR #377](https://github.com/nf-core/proteinfold/pull/377)] - Fix sequence msa synch for af2 split.
- [[#380](https://github.com/nf-core/proteinfold/issues/380)] - Fixes alphafold2_model_preset bug on retry.
- [[#382](https://github.com/nf-core/proteinfold/issues/382)] - Readds `--full_dbs` as a global option.
- [[#378](https://github.com/nf-core/proteinfold/issues/378)] - Fix nested obsolete pdbs from pdb70.
- [[#388](https://github.com/nf-core/proteinfold/issues/388)] - Fix colabfold prefix handling for output metrics.
- [[#387](https://github.com/nf-core/proteinfold/issues/387)] - Fix alphafold2_standard obsolete.dat path error.
- [[#389](https://github.com/nf-core/proteinfold/issues/389)] - Locked version numbers for HelixFold3 image to prevent bug caused by newer mamba versions.
- [[PR #397](https://github.com/nf-core/proteinfold/pull/397)] - Fix AF2 mgnify handling and improve version reporting for AlphaFold2 containers.
- [[PR #398](https://github.com/nf-core/proteinfold/pull/398)] - Fix issues with PREPARE_DBS subworkflows.
- [[PR #399](https://github.com/nf-core/proteinfold/pulls/399)] - Update alphafold2 and alphafold2_pred Dockerfiles.
- [[PR #404](https://github.com/nf-core/proteinfold/pulls/404)] - Boltz cache files moved to workdir, fixed version checks and Boltz stubRun.
- [[#401](https://github.com/nf-core/proteinfold/issues/401)] - Get rid of symlinking in the prediction tools processes when using "PREPARE_DBS" subworkflows
- [[#410](https://github.com/nf-core/proteinfold/issues/410)] - Switch RosettaFold2NA to Boltz-style multi-chain FASTA inputs and drop the interactions sheet.
- [[PR #407](https://github.com/nf-core/proteinfold/pulls/407)] - Several changes to meet nf-core standards.
- [[PR #409](https://github.com/nf-core/proteinfold/pulls/409)] - Force single pdb workflow outputs to return as a list
- [[PR #396](https://github.com/nf-core/proteinfold/pulls/396)] - Split ColabFold into separate optimised containers with version pinning and significant size reduction.
- [[#412](https://github.com/nf-core/proteinfold/issues/412)] - Substitute "/" with "\_" from fasta headers used to name files when using "--split_fasta".
- [[PR #424](https://github.com/nf-core/proteinfold/pulls/424)] - Bump docker image version for release to 2.0.0, make code more friendly with Nextflow language server and other format issues/fixes.
- [[#423](https://github.com/nf-core/proteinfold/issues/423)] - Generate json workflow using bioflow-insight.
- [[#425](https://github.com/nf-core/proteinfold/issues/425)] - Pass as a single input channel fasta and features to get rid of meta2 in RUN_ALPHAFOLD2_PRED.
- [[#440](https://github.com/nf-core/proteinfold/issues/440)] - Support single-letter RF2NA type tags (`type=P/R/D/S`) in ROSETTAFOLD2NA FASTA headers.
- [[PR #442](https://github.com/nf-core/proteinfold/pulls/442)] - Bump version 2.6.1 of nf-schema, Nextflow minimum version to 25.10.2 and update utils_nfschema_plugin subworkflow.
- [[PR #443](https://github.com/nf-core/proteinfold/pull/443)] - Add documentation guide for contributing new prediction modes.
- [[PR #446](https://github.com/nf-core/proteinfold/pulls/446)] - Fix warnings from Nextflow lint.
- [[PR #451](https://github.com/nf-core/proteinfold/pulls/451)] - Remove af2 multimer padding from msa plots.
- [[#417](https://github.com/nf-core/proteinfold/issues/417)] - Add `boltz_use_kernels` parameter to enable/disable using optimized Triton-based CUDA kernels CUDA kernels for Boltz inference.
- [[#417](https://github.com/nf-core/proteinfold/issues/417)] - Handle incompatible CUDA kernel errors in Boltz by automatically retrying with `--use_kernels` false.
- [[#285](https://github.com/nf-core/proteinfold/issues/285)] - Adding contributors to manifest.
- [[PR #460](https://github.com/nf-core/proteinfold/pulls/460)] - Use `nvidia-smi` to obtain number of SM.
- [[PR #454](https://github.com/nf-core/proteinfold/pulls/454)] - Update publishdir patterns for alphafold2 modules.
- [[PR #458](https://github.com/nf-core/proteinfold/pulls/458)] - Update publishdir patterns for colabfold module.
- [[#313](https://github.com/nf-core/proteinfold/issues/313)] - Harmonize colabfold metrics extraction with other modes.
- [[#455](https://github.com/nf-core/proteinfold/issues/455)] - Fix colabfold monomer inheriting id from fasta header.
- [[#457](https://github.com/nf-core/proteinfold/issues/457)] - Fix colabfold multimer always downloading model weights.
- [[PR #461](https://github.com/nf-core/proteinfold/pulls/461)] - Update publishdir patterns for HelixFold3 module
- [[PR #462](https://github.com/nf-core/proteinfold/pulls/462)] - Update publishdir patterns for RoseTTAFold-All-Atom modules
- [[PR #464](https://github.com/nf-core/proteinfold/pulls/454)] - Update publishdir patterns for Boltz module
- [[PR #466](https://github.com/nf-core/proteinfold/pulls/464)] - Update module conf and publishdir patterns for ESMFold, pass through container args
- [[PR #469](https://github.com/nf-core/proteinfold/pulls/454)] - HTML reports now in /reports output directory
- [[PR #468](https://github.com/nf-core/proteinfold/pulls/468)] - Update publishdir patterns for Alphafold3 module
- [[PR #471](https://github.com/nf-core/proteinfold/pulls/471)] - Update publishdir patterns for Rosettafold2na module
- [[#473](https://github.com/nf-core/proteinfold/issues/473)] - Add nf-test for `rosettafold-aa`, `rosettafold2na`, `helixfold3` and `boltz` modes.
- [[PR #475](https://github.com/nf-core/proteinfold/pulls/475)] - Update and simplify outputs.md with the latest structure
- [[#480](https://github.com/nf-core/proteinfold/issues/480)] - Make version reporting consistent for all local modules.
- [[PR #482](https://github.com/nf-core/proteinfold/pulls/482)] - Update utils_nfschema to fix help message with strict syntax.
- [[PR #483](https://github.com/nf-core/proteinfold/pulls/483)] - Move foldseek logic to the `post_processing` subworkflow and set sensible time to aria2 processes.
- [[PR #492](https://github.com/nf-core/proteinfold/pulls/492)] - Clean TODOs from code and create issues instead for 2.0.0 release preparation.
- [[PR #493](https://github.com/nf-core/proteinfold/pulls/493)] - Standardise Dockerfiles labels and bump version 2.0.0 to prepare release.
- [[#494](https://github.com/nf-core/proteinfold/issues/494)] - Publish Colabfold DBs when downloaded to be directly consumable using `colabfold_db` parameter.
- [[#496](https://github.com/nf-core/proteinfold/issues/496)] - Publish all DBs when downloaded to be directly consumable using the corresponding mode parameter.
- [[#494](https://github.com/nf-core/proteinfold/issues/494)] - Publish Colabfold DBs when downloaded to be directly consumable using `colabfold_db` parameter.
- [[#499](https://github.com/nf-core/proteinfold/issues/499)] - Get rid of `ENTRYPOINT` in alphafold2 dockerfiles.
- [[PR #501](https://github.com/nf-core/proteinfold/pulls/501)] - Move python code of `BOLTZ_FASTA` to a python script in `bin`.
- [[#503](https://github.com/nf-core/proteinfold/issues/503)] - Add checkIfExists validation to user-provided database paths across all prepare DB subworkflows.
- [[#507](https://github.com/nf-core/proteinfold/issues/507)] - Implement missing full tests and check that the others work before release 2.0.0.
- [[PR #509](https://github.com/nf-core/proteinfold/pulls/509)] - Setup gpu environment for AWS full tests.
- [[#519](https://github.com/nf-core/proteinfold/issues/519)] - Fix AWS full test before release 2.0.0.
- [[PR #525](https://github.com/nf-core/proteinfold/pulls/525)] - Reduce AlphaFold2 multimer full test to a single replicate.
- [[PR #527](https://github.com/nf-core/proteinfold/pulls/527)] - Auto-detect multimer vs monomer and validate unique split.
- [[PR #531](https://github.com/nf-core/proteinfold/pulls/531)] - Fix alphafold2_random_seed type.
- [[PR #538](https://github.com/nf-core/proteinfold/pulls/538)] - Bump version 2.0.0 for release preparation.
- [[PR #563](https://github.com/nf-core/proteinfold/pulls/563)] - Fix boltz csv sync.
- [[PR #570](https://github.com/nf-core/proteinfold/pulls/570)] - Update parameters table in changelog.

### Parameters

| Old parameter                | New parameter                               |
| ---------------------------- | ------------------------------------------- |
| `--max_template_date`        | `--alphafold2_max_template_date`            |
| `--bfd_link`                 | `--alphafold2_bfd_link`                     |
| `--small_bfd_link`           | `--alphafold2_small_bfd_link`               |
| `--mgnify_link`              | `--alphafold2_mgnify_link`                  |
| `--pdb70_link`               | `--alphafold2_pdb70_link`                   |
| `--pdb_mmcif_link`           | `--alphafold2_pdb_mmcif_link`               |
| `--pdb_obsolete_link`        | `--alphafold2_pdb_obsolete_link`            |
| `--uniref30_alphafold2_link` | `--alphafold2_uniref30_link`                |
| `--uniref90_link`            | `--alphafold2_uniref90_link`                |
| `--pdb_seqres_link`          | `--alphafold2_pdb_seqres_link`              |
| `--uniprot_sprot_link`       | `--alphafold2_uniprot_sprot_link`           |
| `--uniprot_trembl_link`      | `--alphafold2_uniprot_trembl_link`          |
| `--bfd_path`                 | `--alphafold2_bfd_path`                     |
| `--small_bfd_path`           | `--alphafold2_small_bfd_path`               |
| `--mgnify_path`              | `--alphafold2_mgnify_path`                  |
| `--pdb70_path`               | `--alphafold2_pdb70_path`                   |
| `--pdb_mmcif_path`           | `--alphafold2_pdb_mmcif_path`               |
| `--uniref30_alphafold2_path` | `--alphafold2_uniref30_path`                |
| `--uniref90_path`            | `--alphafold2_uniref90_path`                |
| `--pdb_seqres_path`          | `--alphafold2_pdb_seqres_path`              |
| `--uniprot_path`             | `--alphafold2_uniprot_path`                 |
| `--colabfold_server`         | `--use_msa_server`                          |
| `--host_url`                 | `--msa_server_url`                          |
| `--uniref30_colabfold_link`  | `--colabfold_uniref30_link`                 |
| `--uniref30_colabfold_path`  | `--colabfold_uniref30_path`                 |
| `--colabfold_db_path`        | `--colabfold_envdb_path`                    |
| `--create_colabfold_index`   | `--colabfold_create_index`                  |
| `--use_amber`                | `--colabfold_use_amber`                     |
| `--use_templates`            | `--colabfold_use_templates`                 |
| `--db_load_mode`             | `--colabfold_db_load_mode`                  |
| `--num_recycles_colabfold`   | `--colabfold_num_recycles`                  |
| `--num_recycles_esmfold`     | `--esmfold_num_recycles`                    |
|                              | `--save_intermediates`                      |
|                              | `--split_fasta`                             |
|                              | `--db`                                      |
|                              | `--alphafold2_full_dbs`                     |
|                              | `--uniref30_prefix`                         |
|                              | `--skip_visualisation`                      |
|                              | `--skip_foldseek`                           |
|                              | `--foldseek_easysearch_arg`                 |
|                              | `--alphafold2_random_seed`                  |
|                              | `--alphafold2_pdb_obsolete_path`            |
|                              | `--alphafold3_db`                           |
|                              | `--alphafold3_small_bfd_link`               |
|                              | `--alphafold3_small_bfd_path`               |
|                              | `--alphafold3_mgnify_link`                  |
|                              | `--alphafold3_mgnify_path`                  |
|                              | `--alphafold3_pdb_mmcif_link`               |
|                              | `--alphafold3_pdb_mmcif_path`               |
|                              | `--alphafold3_uniref90_link`                |
|                              | `--alphafold3_uniref90_path`                |
|                              | `--alphafold3_pdb_seqres_link`              |
|                              | `--alphafold3_pdb_seqres_path`              |
|                              | `--alphafold3_uniprot_link`                 |
|                              | `--alphafold3_uniprot_path`                 |
|                              | `--alphafold3_params_path`                  |
|                              | `--alphafold3_rnacentral_link`              |
|                              | `--alphafold3_rnacentral_path`              |
|                              | `--alphafold3_nt_rna_link`                  |
|                              | `--alphafold3_nt_rna_path`                  |
|                              | `--alphafold3_rfam_link`                    |
|                              | `--alphafold3_rfam_path`                    |
|                              | `--boltz_model`                             |
|                              | `--boltz_use_potentials`                    |
|                              | `--boltz_use_kernels`                       |
|                              | `--boltz_ccd_link`                          |
|                              | `--boltz_ccd_path`                          |
|                              | `--boltz_model_link`                        |
|                              | `--boltz_model_path`                        |
|                              | `--boltz2_aff_link`                         |
|                              | `--boltz2_aff_path`                         |
|                              | `--boltz2_conf_link`                        |
|                              | `--boltz2_conf_path`                        |
|                              | `--boltz2_mols_link`                        |
|                              | `--boltz2_mols_path`                        |
|                              | `--boltz_db`                                |
|                              | `--helixfold3_db`                           |
|                              | `--helixfold3_precision`                    |
|                              | `--helixfold3_infer_times`                  |
|                              | `--helixfold3_max_template_date`            |
|                              | `--helixfold3_uniclust30_link`              |
|                              | `--helixfold3_uniclust30_path`              |
|                              | `--helixfold3_ccd_preprocessed_link`        |
|                              | `--helixfold3_ccd_preprocessed_path`        |
|                              | `--helixfold3_rfam_link`                    |
|                              | `--helixfold3_rfam_path`                    |
|                              | `--helixfold3_init_models_link`             |
|                              | `--helixfold3_init_models_path`             |
|                              | `--helixfold3_bfd_link`                     |
|                              | `--helixfold3_bfd_path`                     |
|                              | `--helixfold3_small_bfd_link`               |
|                              | `--helixfold3_small_bfd_path`               |
|                              | `--helixfold3_uniprot_sprot_link`           |
|                              | `--helixfold3_uniprot_trembl_link`          |
|                              | `--helixfold3_uniprot_path`                 |
|                              | `--helixfold3_pdb_seqres_link`              |
|                              | `--helixfold3_pdb_seqres_path`              |
|                              | `--helixfold3_uniref90_link`                |
|                              | `--helixfold3_uniref90_path`                |
|                              | `--helixfold3_mgnify_link`                  |
|                              | `--helixfold3_mgnify_path`                  |
|                              | `--helixfold3_pdb_mmcif_link`               |
|                              | `--helixfold3_pdb_mmcif_path`               |
|                              | `--helixfold3_obsolete_link`                |
|                              | `--helixfold3_obsolete_path`                |
|                              | `--helixfold3_maxit_src_link`               |
|                              | `--helixfold3_maxit_src_path`               |
|                              | `--rosettafold_all_atom_db`                 |
|                              | `--rosettafold_all_atom_uniref30_link`      |
|                              | `--rosettafold_all_atom_uniref30_path`      |
|                              | `--rosettafold_all_atom_pdb100_link`        |
|                              | `--rosettafold_all_atom_pdb100_path`        |
|                              | `--rosettafold_all_atom_bfd_link`           |
|                              | `--rosettafold_all_atom_bfd_path`           |
|                              | `--rosettafold_all_atom_paper_weights_link` |
|                              | `--rosettafold_all_atom_paper_weights_path` |
|                              | `--rosettafold2na_db`                       |
|                              | `--rosettafold2na_uniref30_link`            |
|                              | `--rosettafold2na_uniref30_path`            |
|                              | `--rosettafold2na_bfd_link`                 |
|                              | `--rosettafold2na_bfd_path`                 |
|                              | `--rosettafold2na_pdb100_link`              |
|                              | `--rosettafold2na_pdb100_path`              |
|                              | `--rosettafold2na_weights_link`             |
|                              | `--rosettafold2na_weights_path`             |
|                              | `--rosettafold2na_rna_path`                 |
|                              | `--rfam_full_region_link`                   |
|                              | `--rfam_cm_link`                            |
|                              | `--rnacentral_rfam_annotations_link`        |
|                              | `--rnacentral_id_mapping_link`              |
|                              | `--rnacentral_sequences_link`               |
| `--max_memory`               |                                             |
| `--max_cpus`                 |                                             |
| `--max_time`                 |                                             |

> **NB:** Parameter has been **updated** if both old and new parameter information is present.
> **NB:** Parameter has been **added** if just the new parameter information is present.
> **NB:** Parameter has been **removed** if parameter information is present only for the old parameter.

## [[1.1.1](https://github.com/nf-core/proteinfold/releases/tag/1.1.1)] - 2025-07-30

### Enhancements & fixes

- Minor patch release to fix multiqc report.

## [[1.1.0](https://github.com/nf-core/proteinfold/releases/tag/1.1.0)] - 2025-06-25

### Credits

Special thanks to the following for their contributions to the release:

- [Adam Talbot](https://github.com/adamrtalbot)
- [Athanasios Baltzis](https://github.com/athbaltzis)
- [Björn Langer](https://github.com/bjlang)
- [Igor Trujnara](https://github.com/itrujnara)
- [Matthias Hörtenhuber](https://github.com/mashehu)
- [Maxime Garcia](https://github.com/maxulysse)
- [Júlia Mir Pedrol](https://github.com/mirpedrol)
- [Ziad Al-Bkhetan](https://github.com/ziadbkh)

Thank you to everyone else that has contributed by reporting bugs, enhancements or in any other way, shape or form.

## [[1.1.0](https://github.com/nf-core/proteinfold/releases/tag/1.1.0)] - 2025-06-21

### Enhancements & fixes

- [[#80](https://github.com/nf-core/proteinfold/pull/80)] - Add `accelerator` directive to GPU processes when `params.use_gpu` is true.
- [[#81](https://github.com/nf-core/proteinfold/pull/81)] - Support multiline fasta for colabfold multimer predictions.
- [[#89](https://github.com/nf-core/proteinfold/pull/89)] - Fix issue with excessive symlinking in the pdb_mmcif database.
- [[PR #91](https://github.com/nf-core/proteinfold/pull/91)] - Update ColabFold version to 1.5.2 and AlphaFold version to 2.3.2
- [[PR #92](https://github.com/nf-core/proteinfold/pull/92)] - Add ESMFold workflow to the pipeline.
- Update metro map to include ESMFold workflow.
- Update modules to remove quay from container url.
- [[nf-core/tools#2286](https://github.com/nf-core/tools/issues/2286)] - Set default container registry outside profile scope.
- [[PR #97](https://github.com/nf-core/proteinfold/pull/97)] - Fix issue with uniref30 missing path when using the full BFD database in AlphaFold.
- [[PR #100](https://github.com/nf-core/proteinfold/pull/100)] - Update containers for AlphaFold2 and ColabFold local modules.
- [[PR #105](https://github.com/nf-core/proteinfold/pull/105)] - Update COLABFOLD_BATCH docker container, metro map figure and nextflow schema description.
- [[PR #106](https://github.com/nf-core/proteinfold/pull/106)] - Add `singularity.registry = 'quay.io'` and bump NF version to 23.04.0
- [[#108](https://github.com/nf-core/proteinfold/issues/108)] - Fix gunzip error when providing too many files when downloading PDBMMCIF database.
- [[PR #111](https://github.com/nf-core/proteinfold/pull/111)] - Update pipeline template to [nf-core/tools 2.9](https://github.com/nf-core/tools/releases/tag/2.9).
- [[PR #112](https://github.com/nf-core/rnaseq/pull/112)] - Use `nf-validation` plugin for parameter and samplesheet validation.
- [[#113](https://github.com/nf-core/proteinfold/pull/113)] - Include esmfold dbs for full data sets.
- [[PR #114](https://github.com/nf-core/rnaseq/pull/114)] - Update paths to test dbs.
- [[PR #117](https://github.com/nf-core/proteinfold/pull/117)] - Update pipeline template to [nf-core/tools 2.10](https://github.com/nf-core/tools/releases/tag/2.10).
- [[PR #132](https://github.com/nf-core/proteinfold/pull/132)] - Remove `lib/` directory.
- [[#135](https://github.com/nf-core/proteinfold/issues/135)] - Reduce Alphafold Docker images sizes.
- [[#115](https://github.com/nf-core/proteinfold/issues/115)] - Throw message error when profile conda is used.
- [[#131](https://github.com/nf-core/proteinfold/issues/131)] - Add esmfold small tests.
- [[#144](https://github.com/nf-core/proteinfold/issues/144)] - Force value channels when providing dbs (downloaded) in `main.nf` to enable the processing of multiple samples.
- [[#147](https://github.com/nf-core/proteinfold/issues/147)] - Update modules to last version.
- [[#145](https://github.com/nf-core/proteinfold/issues/145)] - Implement test to check the processes/subworkflows triggered when downloading the databases.
- [[#130](https://github.com/nf-core/proteinfold/issues/130)] - Add `--skip_multiqc` parameter.
- [[PR #154](https://github.com/nf-core/proteinfold/pull/154)] - Update pipeline template to [nf-core/tools 2.14.1](https://github.com/nf-core/tools/releases/tag/2.14.1).
- [[#148](https://github.com/nf-core/proteinfold/issues/148)] - Update Colabfold DBs.
- [[PR #159](https://github.com/nf-core/proteinfold/pull/159)] - Update `mgnify` paths to new available version.
- [[PR ##163](https://github.com/nf-core/proteinfold/pull/163)] - Fix full test CI.
- [[#150]](https://github.com/nf-core/proteinfold/issues/150)] - Add thanks to the AWS Open Data Sponsorship program in `README.md`.
- [[PR ##166](https://github.com/nf-core/proteinfold/pull/166)] - Create 2 different parameters for Colabfold and ESMfold number of recycles.

### Parameters

| Old parameter         | New parameter                            |
| --------------------- | ---------------------------------------- |
| `--uniclust30`        |                                          |
| `--bfd`               | `--bfd_link`                             |
| `--small_bfd`         | `--small_bfd_link`                       |
| `--alphafold2_params` | `--alphafold2_params_link`               |
| `--mgnify`            | `--mgnify_link`                          |
| `--pdb70`             | `--pdb70_link`                           |
| `--pdb_mmcif`         | `--pdb_mmcif_link`                       |
| `--pdb_obsolete`      | `--pdb_obsolete_link`                    |
| `--uniref90`          | `--uniref90_link`                        |
| `--pdb_seqres`        | `--pdb_seqres_link`                      |
| `--uniprot_sprot`     | `--uniprot_sprot_link`                   |
| `--uniprot_trembl`    | `--uniprot_trembl_link`                  |
| `--uniclust30_path`   | `--uniref30_alphafold2_path`             |
| `--uniref30`          | `--colabfold_uniref30_link`              |
| `--uniref30_path`     | `--colabfold_uniref30_path`              |
| `--num_recycle`       | `--num_recycles_colabfold`               |
|                       | `--num_recycles_esmfold`                 |
|                       | `--uniref30_alphafold2_link`             |
|                       | `--esmfold_db`                           |
|                       | `--esmfold_model_preset`                 |
|                       | `--esmfold_3B_v1`                        |
|                       | `--esm2_t36_3B_UR50D`                    |
|                       | `--esm2_t36_3B_UR50D_contact_regression` |
|                       | `--esmfold_params_path`                  |
|                       | `--skip_multiqc`                         |
|                       | `--rosettafold_all_atom_db`              |
|                       | `--helixfold3_db`                        |

> **NB:** Parameter has been **updated** if both old and new parameter information is present.
> **NB:** Parameter has been **added** if just the new parameter information is present.
> **NB:** Parameter has been **removed** if parameter information isn't present.

## 1.0.0 - White Silver Reebok

Initial release of nf-core/proteinfold, created with the [nf-core](https://nf-co.re/) template.

### Enhancements & fixes

- Updated pipeline template to [nf-core/tools 2.7.2](https://github.com/nf-core/tools/releases/tag/2.7.2)
