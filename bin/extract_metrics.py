#!/usr/bin/env python3

import os
import argparse
import json
import math
import sys
import warnings
#import torch moved to a conditional import since too bulky import if not used
import re
from utils import plddt_from_struct_b_factor, get_chain_ids


"""Per-sample metric extraction helpers for the packed metric stores.

A library, not a CLI: pack_metrics.py drives the extraction once per
inference batch and writes the packed stores (see metrics_store.py), and
the report integer-encodes the a3m MSA directly against the predicted
structure. The per-metric TSV writers this module used to carry are
gone with the TSV interchange.
"""


# Mapping of characters to integers for MSA parsing.
# 20 is for unknown characters, and 21 is for gaps.
AA_to_int = {
    "A": 0, "C": 1, "D": 2, "E": 3, "F": 4, "G": 5, "H": 6, "I": 7, "K": 8, "L": 9,
    "M": 10, "N": 11, "P": 12, "Q": 13, "R": 14, "S": 15, "T": 16, "V": 17, "W": 18, "Y": 19,
   ".": 20, "-": 21
}


def parse_a3m_cardinality_header(first_line):
    """Parse a ColabFold complex-a3m header '#len1,...,lenN\tcard1,...,cardN'.

    ColabFold writes complex a3m files with every MSA row collapsed to one
    span per unique entity (colabfold.input.msa_to_str resets cardinality to
    1 before building the rows); the copy counts live only in this header,
    and ColabFold's own reader expands them. Returns (lengths, cardinalities)
    or None for plain single-chain a3m files and unrecognised headers.
    """
    if not first_line.startswith("#"):
        return None
    fields = first_line[1:].split("\t")
    if len(fields) < 2:
        return None
    try:
        lengths = [int(x) for x in fields[0].split(",")]
        cards = [int(x) for x in fields[1].split(",")]
    except ValueError:
        return None
    if not lengths or len(lengths) != len(cards):
        return None
    if any(length <= 0 for length in lengths) or any(card <= 0 for card in cards):
        return None
    return lengths, cards


def read_structure_polymer_sequences(struct_file):
    """Ordered (chain id, one-letter sequence) for a structure's polymer chains.

    Order matters: prediction outputs arrange chains in the featurised batch
    order, which for AF3-family backends is the sorted-chain order rather than
    the input order, and the MSA coverage plot aligns its columns against this
    order. Waters are skipped and non-standard residues map to X so modified
    polymer chains still match their a3m entity; ligand-only chains (every
    residue a HETATM) are excluded since they carry no MSA columns.
    """
    from Bio import PDB
    if str(struct_file).endswith(".pdb"):
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure("msa_order", struct_file)
    elif str(struct_file).endswith(".cif"):
        parser = PDB.MMCIFParser(QUIET=True)
        structure = parser.get_structure("msa_order", struct_file)
    else:
        raise ValueError(f"{struct_file} is neither a PDB or mmCIF file!")
    chains = []
    for model in structure:
        for chain in model:
            letters = []
            has_polymer = False
            for residue in chain:
                hetflag = residue.id[0]
                if hetflag == "W":
                    continue
                if hetflag == " ":
                    has_polymer = True
                letters.append(PDB.Polypeptide.protein_letters_3to1.get(residue.resname.upper(), "X"))
            # A chain whose residues are all HETATM records is a ligand (or an
            # exotic single-modified-residue chain, which the sequence match
            # below would reject anyway, falling back to the collapsed MSA).
            if letters and has_polymer:
                chains.append((chain.id, "".join(letters)))
        break  # first model only - predictions carry a single model
    return chains


def order_copies_by_sequences(entity_sequences, cards, structure_sequences):
    """Order an MSA's entity copies into a structure's chain order by sequence.

    Used for a3m inputs, which carry no chain ids: each structure polymer
    chain is matched to an unused entity copy by exact one-letter sequence.
    Copies of one entity share a sequence and MSA, so they are
    interchangeable. Returns the (entity, copy) pairs in structure order, or
    None when any chain (or copy) stays unmatched.
    """
    groups = [(entity, copy) for entity, card in enumerate(cards) for copy in range(card)]
    used = set()
    order = []
    for _, chain_sequence in structure_sequences:
        match = next(
            (
                g for g, (entity, _) in enumerate(groups)
                if g not in used and entity_sequences[entity] == chain_sequence
            ),
            None,
        )
        if match is None:
            return None
        used.add(match)
        order.append(groups[match])
    if len(used) != len(groups):
        return None
    return order


def a3m_to_int(a3m_file, structure=None):
    """
    Convert an A3M MSA representation into an integer representation (0-21).

    (numpy is imported lazily: the metric-packing path never reaches this
    function, and the CI hosts that build test fixtures have no numpy.)

    Complex a3m files written by ColabFold collapse every entity to one span
    and carry the copy counts in a '#lengths\tcardinalities' header. The rows
    stay collapsed (the true merged depth); when a predicted structure is
    available the copy layout is matched against the structure's chains - by
    chain id when the a3m is one the pipeline re-serialised from a named
    input, otherwise by sequence - and returned as the display span order for
    the report, which splits the copies out after sorting the rows by
    identity. Any deviation from the expected layout returns the plain
    collapsed conversion without a layout, which downstream viewers treat as
    unlinked rather than misaligned.

    Returns (rows, spans); spans is None outside the '#'-header case or when
    the copies cannot be matched.
    """
    with open(a3m_file, "r") as f:
        lines = f.read().splitlines()

    import numpy as np

    # Convert each sequence in the MSA (the '#'-header line, if any, is
    # skipped like any other non-FASTA first line).
    int_sequences = []
    for idx, line in enumerate(lines):
        if idx == 0 and not line.startswith(">"):  # If there's an additional header (non-FASTA) skip it. E.g ColabFold
            continue

        if not line.startswith(">"):  # Ignore header lines
            filtered_line = ''.join(char for char in line if not char.islower()) # Remove inserts (lower-case chars) in a3m
            int_sequence = [AA_to_int.get(char.upper(), 20) for char in filtered_line]
            int_sequences.append(int_sequence)

    int_sequences_array = np.array(int_sequences, dtype=object)

    spans = None
    card = parse_a3m_cardinality_header(lines[0] if lines else "")
    if card is not None and structure is not None and len(int_sequences):
        lengths, cards = card
        if sum(lengths) == len(int_sequences[0]):
            int_to_letter = {v: k for k, v in AA_to_int.items() if k != "."}
            entity_sequences = [
                "".join(int_to_letter.get(value, "X") for value in int_sequences[0][offset:offset + length])
                for offset, length in zip(np.cumsum([0] + lengths[:-1]), lengths)
            ]
            order = order_copies_by_sequences(
                entity_sequences, cards, read_structure_polymer_sequences(structure)
            )
            if order is not None:
                spans = [(lengths[entity], entity) for entity, _ in order]
            else:
                warnings.warn(
                    f"{a3m_file}: could not match every MSA entity copy to a "
                    "predicted chain; keeping the collapsed MSA so the "
                    "coverage plot stays unlinked instead of misaligned"
                )
    return int_sequences_array, spans


def entity_map_from_af3_json(json_path, structure=None):
    """Chain groups per entity from an AlphaFold3-format JSON.

    Every entity kind (protein, ligand, RNA, DNA) carries an 'id' or an id
    list, with one entry per copy of the entity - the grouping the report's
    entity colouring needs, which the predicted structure alone cannot
    provide (it has no notion of which chains are copies). Returns
    [{'label': 'A+C', 'chains': ['A', 'C']}, ...] in input order, each
    entity's chains listed in the predicted structure's chain order so the
    labels read in the order the viewer shows them.
    """
    with open(json_path, encoding="utf-8") as handle:
        document = json.load(handle)
    if isinstance(document, list):
        if len(document) != 1:
            raise ValueError(
                "ColabFold2 requires one AlphaFold3 job per samplesheet row; "
                f"the JSON contains {len(document)} jobs"
            )
        document = document[0]
    entities = []
    for entity in document.get("sequences", []):
        if not isinstance(entity, dict):
            continue
        payload = next((v for v in entity.values() if isinstance(v, dict)), None)
        if payload is None:
            continue
        ids = payload.get("id")
        id_list = list(ids) if isinstance(ids, list) else ([ids] if ids else [])
        if id_list:
            entities.append(id_list)
    if not entities:
        return []
    if structure is not None:
        chain_order = {chain_id: ix for ix, chain_id in enumerate(get_chain_ids(structure))}
        entities = [
            sorted(id_list, key=lambda cid: chain_order.get(cid, len(chain_order)))
            for id_list in entities
        ]
    return [{"label": "+".join(id_list), "chains": list(id_list)} for id_list in entities]


def token_chain_runs(token_chain_ids, pae_data):
    """Run-length pairs describing the PAE token-space chain layout.

    AF3-dialect outputs score one token per polymer residue but one token
    per atom for ligands, so the matrix can cover more positions than the
    structure has residues. The per-token chain ids are compressed into
    [chain_id, count] runs so the packed scalar store stays small; consumers
    must verify that the run lengths sum to the matrix size before trusting
    it. Returns None when the ids are absent or do not cover the matrix.
    """
    if not isinstance(token_chain_ids, list) or len(token_chain_ids) != len(pae_data):
        return None
    runs = []
    for chain_id in token_chain_ids:
        if runs and runs[-1][0] == chain_id:
            runs[-1][1] += 1
        else:
            runs.append([str(chain_id), 1])
    return runs


def format_pair_score_rows(pair_score_entries, pair_labels=None):
    if pair_labels is None:
        pair_labels = sorted({label for score_values in pair_score_entries.values() for label, _ in score_values})

    rows = [[""] + pair_labels]
    for model_idx, score_values in sorted(pair_score_entries.items(), key=lambda item: sort_model_label(item[0])):
        score_map = {label: value for label, value in score_values}
        rows.append([model_idx] + [f"{score_map[label]:.4f}" if label in score_map else "n/a" for label in pair_labels])

    return [list(row) for row in zip(*rows)]


def sort_model_label(label):
    try:
        return (0, int(label))
    except (TypeError, ValueError):
        return (1, str(label))


def infer_model_rank(file_path):
    normalized_path = file_path.replace(os.sep, "/")
    rank_patterns = [
        r"ranked_(\d+)",
        r"_rank_(\d+)",
        r"-rank(\d+)(?:/|$)",
        r"_model_(\d+)",
    ]

    for pattern in rank_patterns:
        match = re.search(pattern, normalized_path)
        if match:
            return int(match.group(1))

    return None


def sort_paths_by_rank(paths):
    def sort_key(path):
        rank = infer_model_rank(path)
        if rank is None:
            warnings.warn(f"Unable to infer model rank from path: {path}; falling back to basename sort")
            return (1, os.path.basename(path))
        return (0, rank, os.path.basename(path))

    return sorted(paths, key=sort_key)


def colabfold_chainwise_rows(data):
    """Read the chainwise metrics surfaced in a colabfold scores JSON.

    The chain-pair metrics come from the scores JSON: the AF3-family
    backends write their confidence head's chain_pair_iptm values and
    per-chain pTM (via the colabfold_batch_af3_chainwise.py wrapper), the
    AlphaFold2 backends write the --calc-extra-ptm pairwise metrics. Both
    report one entry per unordered pair: the on-diagonal (A:A) rows are
    the per-chain pTM and the off-diagonal (A:B) rows the pairwise
    interface ipTM. Returns an empty list for monomer models, which have
    no interface pairs.
    """
    entries = []
    per_chain_ptm = data.get("per_chain_ptm") or {}
    for chain_id, value in per_chain_ptm.items():
        try:
            entries.append((f"{chain_id}:{chain_id}", float(value)))
        except (TypeError, ValueError):
            continue
    for pair_label, value in (data.get("pairwise_iptm") or {}).items():
        chains = pair_label.split("-")
        if len(chains) != 2:
            continue
        try:
            entries.append((f"{chains[0]}:{chains[1]}", float(value)))
        except (TypeError, ValueError):
            continue
    # No off-diagonal pairs means a monomer: nothing beyond the global
    # scores is worth emitting.
    has_pairs = any(label.split(":")[0] != label.split(":")[1] for label, _ in entries)
    return entries if has_pairs else []


def _scores_json_is_structure_only(scores_files):
    if not scores_files:
        return False
    parsed = []
    for fn in scores_files:
        try:
            with open(fn) as f:
                parsed.append((fn, json.load(f)))
        except (OSError, json.JSONDecodeError):
            parsed.append((fn, None))
    if all(data is None for _, data in parsed):
        raise SystemExit(
            f"None of the {len(scores_files)} paired scores JSON file(s) could be read "
            f"(first failure: {parsed[0][0]}). The extraction inputs are broken, so the "
            "run cannot be classified as structure-only or confidence; refusing to "
            "emit a potentially misleading pLDDT table. Check that the scores JSONs "
            "exist, are readable and contain valid JSON."
        )
    for _, data in parsed:
        if data is None:
            return False
        if "ptm" in data:
            return False
        ranking_score = data.get("ranking_score")
        if ranking_score is not None:
            try:
                if not math.isnan(float(ranking_score)):
                    return False
            except (TypeError, ValueError):
                return False
    return True


def _model_type_from_scores_path(scores_path):
    match = re.search(r"_scores_rank_\d+_(.+)_seed_\d+_sample_\d+\.json$", os.path.basename(scores_path))
    return match.group(1) if match and match.group(1) else "unknown"


def compute_plddt_columns(structures, scores_files=None, name="untitled"):
    """
    Compute per-rank pLDDT columns from structure B-factors, plus the
    structure-only classification shared by the TSV writer and the packed
    metric store.
    """
    sorted_structures = sort_paths_by_rank(structures)
    plddt_cols = [plddt_from_struct_b_factor(structure) for structure in sorted_structures]
    res_counts = [len(plddt_col) for plddt_col in plddt_cols]

    if len(set(res_counts)) != 1:
        raise ValueError("Not all structures have the same number of residues!")

    structure_only = all(all(value <= 0 for value in plddt_col) for plddt_col in plddt_cols) and _scores_json_is_structure_only(scores_files)
    if structure_only:
        model_types = sorted({_model_type_from_scores_path(fn) for fn in scores_files})
        print(f"{name}: structure-only model ({', '.join(model_types)}): pLDDT/PAE unavailable (no confidence head)")

    rank_names = []
    for idx, structure in enumerate(sorted_structures):
        rank = infer_model_rank(structure)
        if rank is None:
            warnings.warn(f"Unable to infer model rank from path: {structure}; falling back to index {idx}")
        rank_names.append(f"rank_{rank}" if rank is not None else f"rank_{idx}")

    return {
        "rank_names": rank_names,
        "ranks": [int(rank_name[len("rank_"):]) for rank_name in rank_names],
        "plddt_cols": plddt_cols,
        "structure_only": structure_only,
        "res_count": res_counts[0],
    }


def collect_colabfold_metrics(colabfold_metrics_files, name="untitled"):
    """
    Extract rank metrics from ColabFold scores JSON files without writing
    anything: shared by the legacy per-sample TSV writer and the packed
    metric store. Returns raw (unformatted) values.
    """
    ptm_rows = []
    iptm_rows = []
    ipsae_rows = []
    chainwise = {}
    chainwise_ipsae = {}
    pae_by_rank = {}
    token_chains_by_rank = {}
    for fn in colabfold_metrics_files:
        with open(fn) as f:
            data = json.load(f)
        rank_id = infer_model_rank(fn)
        if rank_id is None:
            raise ValueError(f"Unable to infer ColabFold rank from metrics filename: {fn}")
        if "pae" in data:
            pae_by_rank[rank_id] = data["pae"]
            runs = token_chain_runs(data.get("token_chain_ids"), data["pae"])
            if runs:
                token_chains_by_rank[rank_id] = runs
        if "ptm" in data:
            ptm_rows.append((f"{rank_id}", data["ptm"]))
        if "iptm" in data:
            iptm_rows.append((f"{rank_id}", data["iptm"]))
        # Global ipSAE: colabfold's native per-chain-pair ipSAE dict from
        # get_interface_scores (the AlphaFold2 backends run it natively;
        # the AF3-family backends get it via
        # colabfold_batch_af3_chainwise.py).
        interface_ipsae = data.get("ipsae")
        if isinstance(interface_ipsae, dict) and interface_ipsae:
            ipsae_rows.append((f"{rank_id}", f"{max(interface_ipsae.values()):.3f}"))
            # The native per-chain-pair ipSAE dict is asymmetric (the
            # alignment runs from each chain against the other), so both
            # orientations are kept in the full matrix.
            chainwise_ipsae[rank_id] = [
                (f"{label.replace('-', ':')}", value) for label, value in interface_ipsae.items()
            ]
        chainwise_entries = colabfold_chainwise_rows(data)
        if chainwise_entries:
            chainwise[rank_id] = chainwise_entries
    return {
        "ptm_rows": ptm_rows,
        "iptm_rows": iptm_rows,
        "ipsae_rows": ipsae_rows,
        "chainwise_iptm": chainwise,
        "chainwise_ipsae": chainwise_ipsae,
        "pae_by_rank": pae_by_rank,
        "token_chains_by_rank": token_chains_by_rank,
    }

