# FABP7 benchmark report

This report compares the AlphaFold DB v6 prediction for human FABP7 (O15540) with chain A of the matching experimental structure, PDB 1FDQ. The saved outputs predate the current MSA provenance fields, so their settings and configuration ID will differ from a newly generated report.

## Result

| Metric             |     Value |
| ------------------ | --------: |
| Evaluation status  |  `scored` |
| lDDT               | **0.910** |
| TM-score           | **0.985** |
| Scored residues    |       131 |
| Reference coverage |      100% |
| Model coverage     |    99.24% |
| OpenStructure      |    2.12.0 |

## Inputs

- Prediction: `/srv/scratch/z3374843/01_Florey/FABPs/AFDB/AF-O15540-F1-model_v6.pdb`
- Experimental reference: PDB 1FDQ, chain A (`../fabp-benchmark-inputs/1fdq_chainA.pdb`)

The original 1FDQ file contains two protein chains, so chain A was extracted to satisfy the benchmark's current single-chain scope.

## Detailed output

- Aggregate CSV: [`benchmark/benchmark_summary.csv`](benchmark/benchmark_summary.csv)
- Per-prediction JSON: [`benchmark/alphafold2/5ec9a651867e5ce710d8f608bc9861029e803e064406ca48923ab4057e1d6f41/FABP7_O15540.json`](benchmark/alphafold2/5ec9a651867e5ce710d8f608bc9861029e803e064406ca48923ab4057e1d6f41/FABP7_O15540.json)
