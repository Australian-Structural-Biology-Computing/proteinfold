# FoldBench comparison

This feature branch adds `bin/foldbench_compare.py` to score existing predictions
and generate an HTML comparison grid against
[Tamarind's FoldBench board](https://app.tamarind.bio/benchmarks?b=tb1).
It does not launch inference. Python 3.10 or newer is required. Report regression
tests run in CI; an end-to-end FoldBench scoring validation remains outstanding.

The current public board covers protein–protein, antibody–antigen, and
protein–ligand interfaces. Its downloaded manifests contained 277, 171, and 558
interfaces respectively when inspected on 30 November 2026. The first two
counts differ from the full upstream target set, so the adapter explicitly
matches board interfaces to the supplied FoldBench manifests and rejects
ambiguous biological assemblies.

## Intended usage

Use the official [FoldBench repository](https://github.com/BEAM-Labs/FoldBench)
at revision `4273f6877d82bd0b2fa476d1b2f34d121cbccc70`, with its evaluation
dependencies installed and OpenStructure **2.11.1**, matching Tamarind's stated
scorer version. The upstream environment file currently specifies a different
OpenStructure version; do not assume it reproduces Tamarind's environment.
The adapter calls the upstream evaluation functions, including imports of its
bundled DockQv2, and bounds worker concurrency. It does not use this pipeline's
masked single-chain scorer.

```console
python3 bin/foldbench_compare.py fetch-reference --output-dir results/tamarind-tb1
python3 bin/foldbench_compare.py score \
  --foldbench-dir /path/to/FoldBench \
  --targets-dir /path/to/FoldBench/targets \
  --ground-truth-dir /path/to/foldbench-reference-cifs \
  --predictions predictions.csv \
  --reference-dir results/tamarind-tb1 \
  --output-dir results/foldbench-comparison \
  --workers 2
```

The prediction manifest requires `model,pdb_id,seed,sample,ranking_score,prediction_path`.
Use a distinct model label for each weights/MSA/settings configuration. Higher
ranking scores must mean higher model confidence. Paths are resolved relative
to the manifest. Preserve full assembly IDs such as `8tuz-assembly1`; do not
replace these with bare PDB IDs. Include all available samples when reproducing
FoldBench's filtering and ranking behavior. References must be the original
FoldBench CIFs, named using the full assembly ID.

Outputs include `grid.html`, `grid.csv`, `per_target.csv`, `paired.csv`, input
hashes, reference download hashes, evaluator revision/version, logs, and raw
official scoring outputs. The grid offers evaluable-only and all-target
denominators. Missing or unscored interfaces count as failures only in the
all-target rate. Selection follows FoldBench: discard unscorable samples, then
select the highest-confidence remaining sample per interface. Quality metrics
never select the prediction. Paired comparisons use shared evaluated interfaces.

Protein–protein and antibody–antigen success requires DockQ ≥ 0.23.
Protein–ligand success requires RMSD < 2 Å and lDDT-PLI > 0.8. Imported
published AlphaFold 3 results retain their original-set label. Tamarind's Chai-1
ligand inputs use stereo SMILES while other tools use CCD codes; the report
retains that comparability note from the downloaded metadata.

`report` can regenerate the grid from existing FoldBench raw result CSVs, with
`--evaluation-dir`, `--targets-dir`, `--reference-dir`, and `--output-dir`.
`--allow-version-mismatch` is available for smoke tests; their HTML reports are
explicitly labelled as not matching Tamarind's scorer version. Regenerated reports
read scorer provenance beside the evaluation directory; use `--provenance` to
specify it when importing a different directory layout.

## Remaining validation

- Extend fixture coverage to real protein and ligand scoring and paired reference exports.
- Run official scoring on small real protein and ligand fixtures under 2.11.1.
- Verify per-target reference evaluability against the current public export.
- Check HTML rendering in a browser. Adapter regression tests run in GitHub Actions.
