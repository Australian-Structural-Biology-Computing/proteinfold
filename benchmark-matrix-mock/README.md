# Multi-protein, multi-method benchmark example

This synthetic example exercises the benchmark report with:

- three proteins (`Kinase_A`, `Receptor_B`, and `Enzyme_C`), each paired with one reference structure;
- three prediction methods (AlphaFold2, ESMFold, and Boltz) using distinct MSA strategies; and
- five seeds for every protein/method combination (45 evaluations total).

Scores were deliberately varied to produce different winning methods across proteins. One Boltz seed for `Enzyme_C` has 0.75 reference coverage, so it is excluded by the 0.8 threshold and appears in the problems table. The structures and scores are test fixtures rather than biological results.

Open [`multiqc/benchmark-matrix_multiqc_report.html`](multiqc/benchmark-matrix_multiqc_report.html) in a browser. It is self-contained. The complete synthetic score matrix is available in [`benchmark/benchmark_summary.csv`](benchmark/benchmark_summary.csv).
