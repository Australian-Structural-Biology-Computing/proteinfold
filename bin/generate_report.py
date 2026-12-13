#!/usr/bin/env python

import math
import os
import sys
import argparse
import glob
import json
from matplotlib import pyplot as plt
import numpy as np
import base64
import re
import warnings
from Bio import PDB

def is_missing_input(path):
    """True when a metric input is absent or empty.

    The inference task signals an unavailable MSA (the ESMFold2
    language-model variants fold without one) with a zero-size TSV, which
    this treats the same as a missing file.
    """
    return not path or not os.path.exists(path) or os.path.getsize(path) == 0
# PAE values above this cap are clipped before quantisation; the report viewer
# uses the same cap, so displayed values and colours stay consistent.
PAE_MAX = 30.0
# Maximum number of MSA rows embedded in the interactive report. Rows are
# sorted by sequence identity before sampling, so the identity gradient of the
# coverage plot is preserved even for very deep MSAs.

def encode_u8_b64(values):
    """Quantise floats in [0, 1] to uint8 and return a base64 string."""
    arr = np.clip(np.round(np.asarray(values, dtype=float) * 255.0), 0, 255).astype(np.uint8)
    return base64.b64encode(arr.tobytes()).decode("ascii")

def encode_pae_payload(pae_matrix, token_runs=None, struct_file=None, residue_list=None):
    """Pack a PAE matrix for the interactive report viewer.

    The matrix comes straight from the packed array store. Token-space chain
    segments (run-length pairs recorded in the scalar store when the
    prediction output carries per-token chain ids) let the viewer draw
    correct chain boundaries. When the tokens can be mapped onto the
    structure's residues - 1:1 for polymer chains of equal length,
    all-tokens-to-one residue for single-residue chains, and by per-residue
    atom counts for ligand chains scored one token per atom - a tokenRes
    uint16 array is embedded as well, so the viewer can cross-highlight
    between the matrix and the structure even though the matrix covers more
    positions than the structure has residues.

    Returns None if the matrix is missing, empty or not square.
    """
    if pae_matrix is None:
        return None
    try:
        pae = np.asarray(pae_matrix, dtype=float)
    except (TypeError, ValueError):
        return None
    token_runs = token_runs or []
    if pae.ndim != 2 or pae.shape[0] == 0 or pae.shape[0] != pae.shape[1]:
        return None
    if not np.isfinite(pae).all():
        pae = np.nan_to_num(pae, nan=PAE_MAX, posinf=PAE_MAX, neginf=0.0)
    scaled = np.clip(pae, 0.0, PAE_MAX) / PAE_MAX
    payload = {
        "size": int(pae.shape[0]),
        "max": PAE_MAX,
        "data": encode_u8_b64(scaled.ravel(order="C")),
    }
    if token_runs:
        payload.update(
            build_token_payload(token_runs, int(pae.shape[0]), struct_file, residue_list)
        )
    return payload


def read_token_chains_from_store(scalar_records, sample_id, model_count):
    """Per-rank PAE token-space chain segments for one sample.

    The value is the run-length pair list extract_metrics records for the
    prediction's per-token chain ids; empty when the store carries none
    (the PAE matrix then has one token per residue and needs no segments).
    """
    per_rank = {}
    for record in scalar_records:
        if record["sample_id"] != sample_id or record["metric"] != "token_chains":
            continue
        value = record.get("value")
        if isinstance(value, list):
            try:
                per_rank[int(record["rank"])] = value
            except (TypeError, ValueError):
                continue
    if not per_rank:
        return [None] * model_count
    rank_offset = 1 if 0 not in per_rank and 1 in per_rank else 0
    runs_by_position = [None] * model_count
    for rank, runs in per_rank.items():
        index = rank - rank_offset
        if 0 <= index < model_count:
            runs_by_position[index] = runs
    return runs_by_position


def read_entity_map_from_store(scalar_records, sample_id):
    """Entity groups for one sample from the packed scalar store.

    Chains declared as copies of one AlphaFold3 entity (an 'id' list on the
    input's entity) share one colour in the report's entity colouring; the
    groups are recorded once per sample (rank 0) by pack_metrics. Returns
    [] for inputs without declared copy groups (FASTA or a3m inputs).
    """
    for record in scalar_records:
        if record["sample_id"] == sample_id and record["metric"] == "entities":
            value = record.get("value")
            if isinstance(value, list):
                return value
    return []


def build_token_payload(token_runs, pae_size, struct_file, residue_list):
    """Token-space chain segments plus an optional token-to-residue map.

    The chain segments come straight from the run-length header. The residue
    map is only emitted when every token can be assigned unambiguously:
    within a chain, equal token and residue counts map 1:1 in order, a single
    residue absorbs all of its chain's tokens, and otherwise the tokens are
    distributed over the chain's residues by atom count when the totals match
    (ligand atoms are scored one token per atom in AF3-dialect outputs).
    """
    payload = {}
    segments = []
    cursor = 0
    for chain_id, count in token_runs:
        count = int(count)
        if count <= 0 or cursor + count > pae_size:
            return {"chains": []}
        segments.append({"chain": str(chain_id), "start": cursor, "end": cursor + count - 1})
        cursor += count
    if cursor != pae_size:
        return {"chains": []}
    payload["chains"] = [[seg["chain"], seg["start"], seg["end"]] for seg in segments]
    if residue_list is None or struct_file is None:
        return payload

    residues_by_chain = {}
    for ix, residue in enumerate(residue_list):
        residues_by_chain.setdefault(residue[0], []).append(ix)

    token_to_residue = [None] * pae_size
    for seg in segments:
        chain_residues = residues_by_chain.get(seg["chain"], [])
        tokens = list(range(seg["start"], seg["end"] + 1))
        if len(tokens) == len(chain_residues):
            for token, residue_ix in zip(tokens, chain_residues):
                token_to_residue[token] = residue_ix
        elif len(chain_residues) == 1:
            for token in tokens:
                token_to_residue[token] = chain_residues[0]
        else:
            # Ligand chains scored per atom: hand out tokens in residue order
            # by cumulative atom count, matching the tokenizer's atom ordering
            atom_counts = get_residue_atom_counts(struct_file)
            chain_atoms = sum(atom_counts[ix] for ix in chain_residues)
            if chain_atoms == len(tokens) and all(atom_counts[ix] > 0 for ix in chain_residues):
                cursor = 0
                for residue_ix in chain_residues:
                    for token in tokens[cursor:cursor + atom_counts[residue_ix]]:
                        token_to_residue[token] = residue_ix
                    cursor += atom_counts[residue_ix]
            else:
                return payload  # ambiguous chain: ship segments without the map
    if any(ix is None for ix in token_to_residue):
        return payload
    payload["tokenRes"] = base64.b64encode(
        np.asarray(token_to_residue, dtype="<u2").tobytes()
    ).decode("ascii")
    return payload

def get_residue_list(struct_file):
    """Ordered [chain id, residue number, residue name, insertion code, is_ligand]
    list for a structure.

    The order must match the residue/token order of the PAE matrix, which for
    prediction outputs follows the input sequence order: chains in file order,
    residues in ascending order within a chain. Waters are excluded because
    they are never scored tokens. HETATM residues (ligands, cofactors,
    modifications) are flagged so the report viewer can give them a fixed,
    selectable lane width on the PAE axes.
    """
    structure = parse_structure(struct_file, "report_ref")
    residues = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] == "W":
                    continue
                hetflag, resseq, icode = residue.id
                residues.append([
                    chain.id,
                    int(resseq),
                    residue.resname,
                    icode.strip() or None,
                    hetflag != " ",
                ])
        break  # first model only - predictions carry a single model
    return residues

def get_residue_atom_counts(struct_file):
    """Atom count per non-water residue, in get_residue_list order.

    Used to distribute per-atom PAE tokens over the residues of a multi-
    residue ligand chain.
    """
    structure = parse_structure(struct_file, "report_ref")
    counts = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] == "W":
                    continue
                counts.append(len(residue))
        break  # first model only - predictions carry a single model
    return counts

def parse_msa_spans_header(first_line):
    """Parse a '#spans\tlengths\tentities' MSA TSV header.

    The header describes the per-copy display layout the extractor verified
    against the predicted structure: one span per chain copy, in display
    column order, each holding its span's residue length and the index of the
    collapsed entity row it mirrors. Returns the (length, entity) span list,
    or None for plain matrices (legacy TSVs, unmatched layouts).
    """
    if not first_line.startswith("#spans"):
        return None
    fields = first_line[len("#spans"):].strip().split("\t")
    if len(fields) != 2:
        return None
    try:
        lengths = [int(x) for x in fields[0].split(",")]
        entities = [int(x) for x in fields[1].split(",")]
    except ValueError:
        return None
    if not lengths or len(lengths) != len(entities):
        return None
    if any(length <= 0 for length in lengths) or any(entity < 0 for entity in entities):
        return None
    return list(zip(lengths, entities))


def expand_sorted_msa(sorted_msa, sorted_identities, spans):
    """Split a sorted collapsed MSA out into one column span per chain copy.

    The rows are sorted and identity-scaled in their collapsed per-entity
    form, and the copies are split out column-wise: every display row carries
    its entity's segment in each of that entity's copy spans, so all copies
    of a subunit render identically row for row, and the row count stays the
    true merged depth. Returns the display matrix (NaN for gaps) and the
    per-row identities, or (None, None) when the spans do not describe the
    collapsed matrix.
    """
    entity_lengths = {}
    for length, entity in spans:
        seen = entity_lengths.setdefault(entity, length)
        if seen != length:
            return None, None
    n_entities = max(entity_lengths) + 1
    if sorted(set(entity_lengths)) != list(range(n_entities)):
        return None, None
    if sum(entity_lengths.values()) != sorted_msa.shape[1]:
        return None, None

    # Collapsed column offset per entity (rows are in entity order) and the
    # collapsed source column for every display column.
    entity_offsets = {}
    position = 0
    for entity in range(n_entities):
        entity_offsets[entity] = position
        position += entity_lengths[entity]
    src_columns = np.concatenate([
        np.arange(entity_offsets[entity], entity_offsets[entity] + length)
        for length, entity in spans
    ])

    values = sorted_msa[:, src_columns]
    display = np.where(values != 21, sorted_identities[:, None], np.nan).astype(np.float32)
    return display, sorted_identities


def _msa_matrix_from_rows(msa, spans, source):
    """Sort an integer MSA by identity and apply the copy-span expansion.

    Core of the coverage matrix computation shared by the packed-flow a3m
    loader and the legacy TSV loader. Returns (n_cols, rows, identities)
    where each covered cell of a row holds that sequence's identity to the
    query (NaN for gaps), identities holds the per-row sequence identity,
    and rows are ordered by ascending identity to the query. Returns None
    for an empty matrix.

    A span layout marks a collapsed multi-copy matrix: identity and sorting
    are computed on the collapsed per-entity rows and the chain copies are
    split out afterwards, so the copies of a subunit render identically.
    """
    if msa is None or msa.size == 0:
        return None

    # A gap-gap pair counts as a match, matching the original per-cell
    # comparison against the full row width.
    seqid = (msa == msa[0]).sum(axis=1) / msa.shape[1]

    seqid_sort = np.argsort(seqid, kind="stable")
    sorted_msa = msa[seqid_sort]
    sorted_identities = seqid[seqid_sort]

    if spans is not None:
        expanded, expanded_ids = expand_sorted_msa(sorted_msa, sorted_identities, spans)
        if expanded is not None:
            return expanded.shape[1], expanded, expanded_ids
        warnings.warn(
            f"{source}: the span layout does not describe the matrix; "
            "treating the collapsed rows as the display layout"
        )

    # A covered cell holds exactly its row's identity, a gap is NaN
    final = np.where(
        sorted_msa != 21,
        sorted_identities[:, None],
        np.nan,
    ).astype(np.float32)

    return msa.shape[1], final, sorted_identities


def _load_msa_tsv(msa_path):
    if is_missing_input(msa_path):
        return None
    with open(msa_path, "r") as in_file:
        first_line = in_file.readline()
    spans = parse_msa_spans_header(first_line)
    msa = np.loadtxt(msa_path, dtype=np.int8, delimiter="\t", ndmin=2, comments="#")
    return _msa_matrix_from_rows(msa, spans, msa_path)


def _load_msa_a3m(msa_path, struct_file=None):
    """Integer-encode an a3m MSA and match its entity copies to the structure.

    The packed flow passes the raw a3m ColabFold wrote instead of an
    integer-encoded TSV; the collapsed complex encoding and the per-copy
    display layout come from extract_metrics.a3m_to_int, matched against
    the top-ranked predicted structure exactly like the inference-time TSV
    writer did.
    """
    if is_missing_input(msa_path):
        return None
    sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
    from extract_metrics import a3m_to_int

    try:
        rows, spans = a3m_to_int(msa_path, structure=struct_file)
    except Exception as error:  # a malformed MSA must not kill the report
        warnings.warn(f"{msa_path}: could not parse the a3m MSA: {error}")
        return None
    if len(rows) == 0:
        return None
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        # Ragged rows (inserts survived collapsing): pad to the modal width
        # like the legacy consumer did, keeping the matrix rectangular.
        width = max(len(row) for row in rows)
        rows = [list(row) + [21] * (width - len(row)) for row in rows]
    msa = np.asarray([[int(value) for value in row] for row in rows], dtype=np.int8)
    return _msa_matrix_from_rows(msa, spans, msa_path)


def load_msa_matrix(msa_path, struct_file=None):
    """Parse an MSA file and compute the sorted identity-scaled coverage matrix.

    Returns (n_cols, rows, identities); None when the MSA file is missing or
    empty. a3m files (the packed flow's MSA interchange) are integer-encoded
    against the top-ranked structure; legacy integer TSVs keep their
    '#spans' header handling. Vectorised over numpy - expanded matrices
    reach tens of millions of cells, which the earlier per-cell Python
    loops held several times over in object memory.
    """
    if str(msa_path).endswith(".a3m"):
        return _load_msa_a3m(msa_path, struct_file=struct_file)
    return _load_msa_tsv(msa_path)

def build_msa_payload(msa_path, struct_file=None):
    """Pack the sorted MSA coverage matrix for the interactive report viewer.

    Values are quantised to uint8; every sequence is embedded and the viewer
    resamples the full matrix into the plot area.
    """
    loaded = load_msa_matrix(msa_path, struct_file=struct_file)
    if loaded is None:
        return None
    n_cols, rows, identities = loaded
    # All rows are embedded - the viewer squeezes the full matrix into the
    # plot area instead of subsampling
    shown = rows
    shown_identities = identities
    # Row 0 is the most similar sequence (the query): the original coverage
    # plot drew the identity-sorted rows with origin="lower", which puts the
    # query at the top of the image
    shown = shown[::-1]
    shown_identities = shown_identities[::-1]
    # A covered cell holds exactly its row's identity, a gap is NaN; the
    # viewer reconstructs the quantised matrix from the 1-bit mask (row-major,
    # MSB first) plus the per-row identities
    mask = np.packbits((~np.isnan(shown)).astype(np.uint8).ravel())
    return {
        "nSeq": int(len(shown)),
        "nSeqShown": int(len(shown)),
        "nCol": int(n_cols),
        "mask": base64.b64encode(mask.tobytes()).decode("ascii"),
        "seqid": encode_u8_b64(shown_identities),
    }

def generate_msa_image(msa_path, name, out_dir, in_type, struct_file=None):
    """Render the static MSA sequence-coverage PNG published with the run.

    The interactive report embeds the same data directly; the PNG stays as a
    lightweight artifact for downstream use.
    """
    loaded = load_msa_matrix(msa_path, struct_file=struct_file)
    if loaded is None:
        return
    xaxis_size, final, _ = loaded

    plt.figure(figsize=(16, 10), dpi=100)
    plt.title("Sequence coverage", fontsize=30, pad=36)
    plt.imshow(
        final,
        interpolation="nearest",
        aspect="auto",
        cmap="rainbow_r",
        vmin=0,
        vmax=1,
        origin="lower",
        extent=(0, xaxis_size, 0, len(final))
    )

    column_counts = (~np.isnan(final)).sum(axis=0)

    plt.plot(column_counts, color="black")
    plt.xlim(0, xaxis_size)
    plt.ylim(0, len(final))

    plt.tick_params(axis="both", which="both", labelsize=18)

    cbar = plt.colorbar()
    cbar.set_label("Sequence identity to query", fontsize=24, labelpad=24)
    cbar.ax.tick_params(labelsize=18)
    plt.xlabel("Positions", fontsize=24, labelpad=24)
    plt.ylabel("Sequences", fontsize=24, labelpad=36)
    plt.savefig(f"{out_dir}/{name}_{in_type}_seq_coverage.png")

def get_structure_parser(struct_file):
    suffix = os.path.splitext(struct_file)[1].lower()
    if suffix == ".pdb":
        return PDB.PDBParser(QUIET=True)
    if suffix in [".cif", ".mmcif"]:
        return PDB.MMCIFParser(QUIET=True)
    raise NotImplementedError("Reporting only supported for .pdb, .cif and .mmcif filetypes")


def parse_structure(struct_file, structure_id):
    parser = get_structure_parser(struct_file)
    return parser.get_structure(structure_id, struct_file)


def natural_path_sort_key(path):
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", str(path))]


def pdb_to_lddt(struct_file, generate_tsv):
    """Per-residue pLDDT for the top-ranked structure, from B-factors.

    Returns (values, average). When generate_tsv is "y" the per-residue values
    are also written next to the structure file as <name>_plddt.tsv.
    """
    plddt_values = []

    structure = parse_structure(struct_file, "")

    for residue in structure.get_residues():
        res_pLDDT_tot = 0
        res_atom_count = 0

        for atom in residue.get_atoms():
            res_atom_count += 1
            res_pLDDT_tot += atom.get_bfactor()

        # Residue-level mean for ESMfold atom-level pLDDT
        res_pLDDT_ave = res_pLDDT_tot / res_atom_count

        if res_pLDDT_ave < 1.0:
            res_pLDDT_ave *= 100
        plddt_values.append(res_pLDDT_ave)

    average = round(sum(plddt_values) / len(plddt_values), 3) if plddt_values else 0.0

    if generate_tsv == "y":
        output_file = f"{os.path.splitext(struct_file)[0]}_plddt.tsv"
        with open(output_file, "w") as outfile:
            outfile.write(" ".join(map(str, plddt_values)) + "\n")

    return plddt_values, average


def read_ranked_scores_from_store(scalar_records, sample_id, metric, model_count):
    """Per-rank scores for one sample, sourced from the packed scalar store.

    Semantics identical to read_ranked_score_tsv: values are rendered at 3
    decimals and ranks are shifted to 0-based positions when the native
    ranking starts at 1.
    """
    scores = ["n/a"] * model_count
    per_rank = {}
    for record in scalar_records:
        if record["sample_id"] != sample_id or record["metric"] != metric or record.get("chain_pair"):
            continue
        try:
            per_rank[int(record["rank"])] = f"{float(record['value']):.3f}"
        except (TypeError, ValueError):
            continue
    rank_offset = 1 if per_rank and 0 not in per_rank and 1 in per_rank else 0
    for rank in sorted(per_rank):
        index = rank - rank_offset
        if 0 <= index < model_count:
            scores[index] = per_rank[rank]
    return scores


def read_pair_scores_from_store(scalar_records, sample_id, metric, model_count):
    """Per-rank chain-pair score maps for one sample, from the packed store.

    Semantics identical to read_pair_score_tsv.
    """
    scores = [{} for _ in range(model_count)]
    per_rank = {}
    for record in scalar_records:
        if record["sample_id"] != sample_id or record["metric"] != metric or not record.get("chain_pair"):
            continue
        try:
            parsed = float(record["value"])
        except (TypeError, ValueError):
            continue
        # Native scores can be NaN for chains without an interface
        # (e.g. ligands); a NaN cell would render as an unreportable
        # block, so it is dropped here like any other missing value
        if not math.isfinite(parsed):
            continue
        per_rank.setdefault(int(record["rank"]), {})[record["chain_pair"]] = f"{parsed:.4f}"
    rank_offset = 1 if per_rank and 0 not in per_rank and 1 in per_rank else 0
    for rank, pairs in per_rank.items():
        index = rank - rank_offset
        if 0 <= index < model_count:
            scores[index] = pairs
    return scores


def build_pair_score_matrices(score_maps):
    matrices = []

    for score_map in score_maps:
        if not score_map:
            matrices.append({"chains": [], "rows": []})
            continue

        chain_ids = sorted(
            {
                chain_id
                for pair_label in score_map.keys()
                for chain_id in pair_label.split(":")
                if ":" in pair_label
            }
        )
        rows = []
        for row_chain in chain_ids:
            row = []
            for col_chain in chain_ids:
                row.append(score_map.get(f"{row_chain}:{col_chain}", ""))
            rows.append(row)

        matrices.append({"chains": chain_ids, "rows": rows})

    return matrices


print("Starting...")

version = "1.0.0"
# Display names keyed by the shorthand mode tokens the pipeline passes as
# --type (the same tokens baked into the report file names); unknown tokens
# fall back to the token itself in programName (see below).
model_name_map = {
    "af2": "AlphaFold2",
    "af3": "AlphaFold3",
    "bz2": "Boltz2",
    "chai1": "Chai1",
    "esm2": "ESMFold2",
    "if2": "IntelliFold2",
    "ob0": "OpenBind0",
    "odde": "OpenDDE",
    "of3": "OpenFold3",
    "px2": "Protenix2",
    "rf3": "RosettaFold3",
}

def render_sample_report(name, in_type, struct_files, msa_path, scalar_records, array_store,
                         html_template, output_dir, generate_tsv="n", file_tag=None,
                         entity_map=None):
    """Render the report artefacts for one sample from packed metric stores.

    The report shows a single prediction per method: only the top-ranked
    structure is embedded, read from the packed scalar/array stores the
    inference task wrote. The template contract (residue list, PAE payload
    with token-space chain segments, MSA coverage matrix, entity groups)
    matches the interactive report template.
    """
    file_tag = file_tag or in_type
    structures = sorted(struct_files, key=natural_path_sort_key)
    # The report shows a single prediction per method: the top-ranked
    # structure. Additional ranked models may be staged for provenance but
    # are not embedded.
    top_structure = structures[0]

    _, plddt_average = pdb_to_lddt(top_structure, generate_tsv)

    generate_msa_image(msa_path, name, output_dir, file_tag, struct_file=top_structure)

    print("generating html report...")
    iptm_score = read_ranked_scores_from_store(scalar_records, name, "iptm", 1)[0]
    ipsae_score = read_ranked_scores_from_store(scalar_records, name, "ipsae", 1)[0]
    # The chainwise iPTM store carries the per-chain pTM on the diagonal and
    # the pairwise interface ipTM off it; the ipSAE store is a full
    # asymmetric chain-pair matrix from colabfold's native interface scores.
    chainwise_matrix = build_pair_score_matrices(
        read_pair_scores_from_store(scalar_records, name, "chainwise_iptm", 1)
    )[0]
    chainwise_ipsae_matrix = build_pair_score_matrices(
        read_pair_scores_from_store(scalar_records, name, "chainwise_ipsae", 1)
    )[0]

    # Residue labels follow the PAE/token order of the top-ranked model.
    # Cross-highlighting between the PAE/MSA and the structure is only
    # enabled when this list length matches the matrix dimensions (checked
    # client-side).
    residue_list = get_residue_list(top_structure)

    # The PAE matrix comes from the packed array store; the token-space
    # chain segments (recorded when the prediction output carries per-token
    # chain ids) power the ligand lanes and the token-to-residue mapping.
    # The top-ranked model is the store's lowest rank, whatever convention
    # the backend's ranking starts at (0- or 1-based).
    pae_ranks = array_store.ranks(name, "pae")
    pae_matrix = array_store.get(name, pae_ranks[0], "pae") if pae_ranks else None
    token_runs = read_token_chains_from_store(scalar_records, name, 1)[0]
    pae_payload = encode_pae_payload(pae_matrix, token_runs, top_structure, residue_list)
    msa_payload = build_msa_payload(msa_path, struct_file=top_structure)

    proteinfold_template = open(html_template, "r").read()

    model_name = os.path.basename(top_structure)
    model_format = "pdb" if os.path.splitext(model_name)[1].lower() == ".pdb" else "mmcif"
    model_data = open(top_structure, "r").read()

    def script_safe_json_dumps(obj):
        """json.dumps with <, > and & escaped, so a payload containing "</script>"
        cannot terminate the enclosing <script type="application/json"> element early."""
        return (
            json.dumps(obj)
            .replace("<", "\\u003c")
            .replace(">", "\\u003e")
            .replace("&", "\\u0026")
        )

    report_config = {
        "sampleName": name,
        "programName": model_name_map.get(in_type.lower(), in_type),
        "structFormat": model_format,
        "model": model_name,
        "modelData": model_data,
        "plddtAverage": plddt_average,
        "iptmScore": iptm_score,
        "ipsaeScore": ipsae_score,
        "chainwise": chainwise_matrix,
        "chainwise_ipsae": chainwise_ipsae_matrix,
        "residues": residue_list,
        "pae": pae_payload,
        "msa": msa_payload,
        "entities": entity_map or [],
    }
    config_blob = (
        '<script type="application/json" id="report-config">'
        f"{script_safe_json_dumps(report_config)}</script>"
    )
    proteinfold_template = proteinfold_template.replace(
        "</head>", f"{config_blob}\n  </head>", 1
    )

    # The template marks optional sections with *-placeholder markers; the
    # Python side swaps in mount points for data that exists and strips the
    # whole section otherwise, so the page never shows empty panels.
    if msa_payload is not None:
        proteinfold_template = proteinfold_template.replace(
            '<div id="seq_cov_placeholder"></div>',
            '<div id="msa-root" class="w-full"></div>',
        )
    else:
        pattern = r'<section[^>]*id="seq_coverage_container".*?</section>'
        proteinfold_template = re.sub(pattern, "", proteinfold_template, flags=re.DOTALL)

    if pae_payload is not None:
        proteinfold_template = proteinfold_template.replace(
            '<div id="pae_placeholder"></div>',
            '<div id="pae-root" class="w-full"></div>',
        )
    else:
        pattern = r'<section[^>]*id="pae_container".*?</section>'
        proteinfold_template = re.sub(pattern, "", proteinfold_template, flags=re.DOTALL)

    with open(
        f"{output_dir}/{name}_{file_tag.lower()}_report.html", "w"
    ) as out_file:
        out_file.write(proteinfold_template)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--type", dest="in_type")
    parser.add_argument(
        "--generate_tsv", choices=["y", "n"], default="n", dest="generate_tsv"
    )
    parser.add_argument("--manifest", required=True,
                        help="TSV: sample_id, packed scalars store, packed arrays store")
    parser.add_argument("--struct-ext", dest="struct_ext", default="cif", choices=["cif", "pdb"])
    parser.add_argument("--output_dir", dest="output_dir")
    parser.add_argument("--html_template", dest="html_template")
    parser.add_argument("--version", action="version", version=f"{version}")
    parser.set_defaults(output_dir="")
    parser.set_defaults(in_type="af3")
    args = parser.parse_args()

    sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
    import extract_metrics
    import metrics_store

    with open(args.manifest) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]

    for fields in rows:
        if len(fields) != 4:
            sys.exit(f"generate_report: malformed manifest line: {fields}")
        sample_id, scalars_path, arrays_path, file_tag = fields

        struct_files = extract_metrics.sort_paths_by_rank(
            glob.glob(f"{sample_id}_rank_*.{args.struct_ext}")
        )
        if not struct_files:
            sys.exit(f"generate_report: no ranked structures staged for {sample_id}")

        scalar_records = list(metrics_store.read_scalars(scalars_path))
        with metrics_store.ArrayStore(arrays_path) as array_store:
            render_sample_report(
                name=sample_id,
                in_type=args.in_type,
                file_tag=file_tag,
                struct_files=struct_files,
                msa_path=f"{sample_id}.a3m",
                scalar_records=scalar_records,
                array_store=array_store,
                html_template=args.html_template,
                output_dir=args.output_dir,
                generate_tsv=args.generate_tsv,
                entity_map=read_entity_map_from_store(scalar_records, sample_id),
            )
        print(f"generate_report: rendered report for {sample_id}")

    print(f"generate_report: rendered {len(rows)} report(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
