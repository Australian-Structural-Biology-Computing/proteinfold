#!/usr/bin/env python3
"""Materialise the per-sample outputs of a batched colabfold_batch run.

colabfold_batch consumes a directory of queries and writes every output
named after the query's job name. With batched inference, one task holds
several samples, so the flat per-sample output surface the pipeline
consumes (top-ranked structure copy, metric TSVs, MSA coverage, entity
map, confidence) is materialised here from the raw prediction directory.

The sample set is derived from the staged query directory: every query is
named ``<sample id><ext>`` (sample ids are sanitised and collision-checked
at ingestion), so the basenames enumerate the batch.

Inputs:
    query_dir   directory of staged per-sample queries (``<id><ext>``)
    raw_dir     colabfold_batch output directory

For every sample this script:
    * copies the top-ranked structure next to the query directory,
    * extracts the per-sample metrics from the scores JSONs,
    * extracts the MSA coverage (AF3 MSA JSON, paired a3m, or empty),
    * creates placeholders for metrics a backend does not produce,
    * hardlinks every ranked structure into ``structures/`` so the batch
      emits one extension-agnostic structures directory,
    * renames the merged chainwise ipSAE store so the per-sample
      ``*_ipsae.tsv`` glob stays collision-free.
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

# Metric TSVs that not every backend produces; a missing metric is an empty
# file, which downstream treats the same as an absent metric.
METRIC_SUFFIXES = ("1_pae", "ptm", "iptm", "ipsae", "chainwise", "chainwise_ipsae", "plddt")

# Exit codes extract_metrics.py reserves for "no reusable MSA in this input";
# both leave an empty MSA TSV behind, which downstream treats the same as a
# missing MSA.
NO_MSA_EXIT_CODES = (2, 3)

QUERY_EXTENSIONS = (".fa", ".faa", ".fasta", ".fna", ".a3m", ".json")


def extract_metrics(*args):
    """Run extract_metrics.py, resolved through PATH like the shell did."""
    result = subprocess.run(["extract_metrics.py", *[str(a) for a in args]])
    return result.returncode


def sample_ids(query_dir):
    ids = [path.name for path in sorted(query_dir.iterdir()) if path.is_file()]
    for name in ids:
        stem, ext = os.path.splitext(name)
        if ext.lower() not in QUERY_EXTENSIONS:
            sys.exit(f"collect_colabfold_batch_outputs: unexpected staged query '{name}'")
        if not stem:
            sys.exit(f"collect_colabfold_batch_outputs: staged query '{name}' has an empty sample id")
    return [os.path.splitext(name)[0] for name in ids]


def hardlink(source, destination):
    try:
        os.link(source, destination)
    except OSError:
        shutil.copy2(source, destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structure-ext", required=True, choices=("pdb", "cif"))
    parser.add_argument("query_dir", type=Path)
    parser.add_argument("raw_dir", type=Path)
    args = parser.parse_args()

    structures_dir = Path("structures")
    structures_dir.mkdir(exist_ok=True)
    ids = sample_ids(args.query_dir)
    if not ids:
        sys.exit("collect_colabfold_batch_outputs: no staged queries found")

    for sample_id in ids:
        ranked = sorted((args.raw_dir).glob(f"{sample_id}_rank_*.{args.structure_ext}"))
        if not ranked:
            sys.exit(f"COLABFOLD2_INFERENCE_BATCH produced no ranked structures for {sample_id}")
        scores = sorted((args.raw_dir).glob(f"{sample_id}_scores_rank_*.json"))
        if not scores:
            sys.exit(f"COLABFOLD2_INFERENCE_BATCH produced no confidence JSON files for {sample_id}")

        shutil.copyfile(ranked[0], f"{sample_id}_colabfold2.{args.structure_ext}")

        status = extract_metrics(
            "--name", sample_id,
            "--colabfold_metrics_files", *scores,
            "--structs", *ranked,
        )
        if status != 0:
            sys.exit(status)

        # The AF3 MSA JSON is the merged MSA the model consumed and names
        # every chain copy, so the coverage columns expand and order exactly;
        # the a3m ColabFold writes back out collapses copies into a
        # cardinality header. It also carries the entity map the report's
        # colouring needs.
        af3_msa_json = args.query_dir / f"{sample_id}.json"
        a3m = args.raw_dir / f"{sample_id}.a3m"
        if af3_msa_json.is_file():
            status = extract_metrics(
                "--name", sample_id,
                "--af3_msa_json", af3_msa_json,
                "--structure", ranked[0],
            )
            if status == 0:
                os.replace(f"{sample_id}_msa.tsv", f"{sample_id}_colabfold2_msa.tsv")
            elif status in NO_MSA_EXIT_CODES:
                Path(f"{sample_id}_colabfold2_msa.tsv").touch()
            else:
                sys.exit(f"COLABFOLD2_INFERENCE_BATCH could not extract the MSA coverage (exit {status})")
        elif a3m.is_file():
            extract_metrics("--name", sample_id, "--paired_a3m", a3m)
            os.replace(f"{sample_id}_msa.tsv", f"{sample_id}_colabfold2_msa.tsv")
        else:
            Path(f"{sample_id}_colabfold2_msa.tsv").touch()

        for suffix in METRIC_SUFFIXES:
            Path(f"{sample_id}_{suffix}.tsv").touch(exist_ok=True)

        # Entity colouring needs declared chain ids; FASTA and a3m inputs have
        # none, and the prediction wrapper only writes the map for inputs that
        # declare them.
        if not Path(f"{sample_id}_entities.json").is_file():
            Path(f"{sample_id}_entities.json").write_text('{"entities": []}\n')

        shutil.copyfile(f"{sample_id}_plddt.tsv", f"{sample_id}_confidence.tsv")

        # The merged chainwise ipSAE store ends in "_ipsae.tsv", which would
        # collide with the per-sample ipSAE glob; carry the store suffix in
        # the name instead so both stay flat.
        store = Path(f"{sample_id}_chainwise_ipsae.tsv")
        if store.is_file():
            store.replace(f"{sample_id}_chainwise_ipsae_store.tsv")

        for structure in ranked:
            hardlink(structure, structures_dir / structure.name)


if __name__ == "__main__":
    main()
