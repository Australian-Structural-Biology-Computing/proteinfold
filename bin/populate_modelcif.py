#!/usr/bin/env python3
"""
Convert protein structure prediction outputs (PDB or mmCIF) to a
modelCIF-compliant mmCIF file.

With aim to be directly depositable in ModelArchive.

Includes metadata supported by the prediction outputs.

When PAE is available, it is linked as an associated file by default.

Can also create .bcif for space reasons
"""

import argparse
import csv
import glob
import os
import re
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

import extract_metrics
import metrics_store
try:
  import yaml
except ImportError:
  yaml = None

import modelcif
import modelcif.model
import modelcif.dumper
import modelcif.qa_metric
import modelcif.protocol
import modelcif.data
import modelcif.associated

from Bio import PDB
from Bio.PDB.Polypeptide import protein_letters_3to1 as _aa3to1

# Static metadata per prediction program: (display_name, url, classification).
# Version is absent — it is resolved at runtime from collected Nextflow version
# metadata so it reflects the actual container/tool version that ran.
_SOFTWARE_INFO = {
    'alphafold2':    ('AlphaFold2',    'https://github.com/google-deepmind/alphafold',    'protein structure prediction'),
    'alphafold3':    ('AlphaFold3',    'https://github.com/google-deepmind/alphafold3',   'protein structure prediction'),
    'boltz2':        ('Boltz2',        'https://github.com/jwohlwend/boltz',              'protein structure prediction'),
    'chai1':         ('Chai-1',        'https://github.com/chaidiscovery/chai-lab',       'protein structure prediction'),
    'esmfold2':      ('ESMFold2',      'unknown',                                         'protein structure prediction'),
    'intellifold2':  ('IntelliFold2',  'unknown',                                         'protein structure prediction'),
    'openbind0':     ('OpenBind',      'unknown',                                         'protein structure prediction'),
    'opendde':       ('OpenDDE',       'unknown',                                         'protein structure prediction'),
    'openfold3':     ('OpenFold3',     'https://github.com/aqlaboratory/openfold3',       'protein structure prediction'),
    'protenix2':     ('Protenix',      'https://github.com/bytedance/Protenix',           'protein structure prediction'),
    'rosettafold3':  ('RoseTTAFold3',  'unknown',                                         'protein structure prediction'),
}

# Tools that can be attributed to the template search step (#579); version,
# when known, comes from the run module's topic: channel via --template_version
# or the template_search_step spec.
_TEMPLATE_SEARCH_TOOLS = {
    'hhsearch':    ('HHsearch',    'https://github.com/soedinglab/hh-suite',      'template search'),
    'hhblits':     ('HHblits',     'https://github.com/soedinglab/hh-suite',      'sequence search'),
    'jackhmmer':   ('JackHMMER',   'https://www.ebi.ac.uk/Tools/hmmer/search/jackhmmer', 'sequence search'),
    'mmseqs2':     ('MMseqs2',     'https://github.com/soedinglab/MMseqs2',       'sequence search'),
    'alphafolddbsearch': ('AlphaFold DB search', 'https://alphafold.ebi.ac.uk', 'template search'),
}

# --plddt-scale values -> modelcif metric types. Values pass through verbatim;
# the scale only declares the metric_name.
_PLDDT_METRIC_CLASSES = {
    'plddt':            modelcif.qa_metric.PLDDT,
    'plddt01':          modelcif.qa_metric.PLDDT01,
    'plddt-allatom':    modelcif.qa_metric.PLDDTAllAtom,
    'plddt-allatom01':  modelcif.qa_metric.PLDDTAllAtom01,
}

def _parse_structure(struct_file):
    """Parse a PDB or mmCIF file with BioPython and return the structure."""
    ext = os.path.splitext(struct_file)[1].lower()
    if ext in ('.cif', '.mmcif'):
        parser = PDB.MMCIFParser(QUIET=True)
    elif ext == '.pdb':
        parser = PDB.PDBParser(QUIET=True)
    else:
        raise ValueError(
            f"Unsupported structure format: {ext} for file {struct_file}"
            "Expected .pdb, .cif, or .mmcif")
    return parser.get_structure('model', struct_file)


def _chain_sequence(chain):
    """Return the single-letter amino-acid sequence for standard residues."""
    seq = []
    for res in chain.get_residues():
        if res.id[0] != ' ':   # skip HETATM records (ligands, waters)
            continue
        seq.append(_aa3to1.get(res.resname.strip(), 'X'))
    return ''.join(seq)


def _read_sw_version(versions_yml, prog):
    """
    Extract the version string for *prog* from nested or topic-collected Nextflow version metadata.

    """
    if versions_yml is None or not os.path.exists(versions_yml):
        return None

    if yaml is None:
        return None

    with open(versions_yml) as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        return None
    # Traditional nf-core versions files nest tools below a process name.
    # The pipeline-wide MultiQC file instead flattens them as
    # "PROCESS:tool": version, so accept both representations.
    wanted = prog.lower().replace('-', '').replace('_', '')
    for process_versions in data.values():
        if isinstance(process_versions, dict):
            for tool_key, version in process_versions.items():
                if str(tool_key).lower().replace('-', '').replace('_', '') == wanted:
                    return version
    for tool_key, version in data.items():
        if str(tool_key).lower().rsplit(':', 1)[-1].replace('-', '').replace('_', '') == wanted:
            return version
    return None


def _read_software_details_yml(software_details):
    """Load software/protocol metadata from an explicit YAML path."""
    if software_details in (None, 'None'):
        return {}
    if not os.path.exists(software_details):
        raise ValueError(f"software_details file not found: {software_details}")
    with open(software_details) as fh:
        data = yaml.safe_load(fh)
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(
            f"software_details YAML must be a mapping/object, got {type(data).__name__}: {software_details}"
        )
    return data


def _deep_merge_dict(base, override):
    """Recursively merge two dicts, preferring values from *override*."""
    out = dict(base)
    for key, value in override.items():
        if (
            key in out
            and isinstance(out[key], dict)
            and isinstance(value, dict)
        ):
            out[key] = _deep_merge_dict(out[key], value)
        else:
            out[key] = value
    return out


def _software_from_spec(spec, fallback_name, fallback_location, fallback_classification, fallback_description, fallback_version=None):
    """Create modelcif.Software from a spec dict with sensible fallbacks."""
    return modelcif.Software(
        name=spec.get('name', fallback_name),
        classification=spec.get('classification', fallback_classification),
        description=spec.get('description', fallback_description),
        location=spec.get('location', fallback_location),
        type=spec.get('type', 'program'),
        version=spec.get('version', fallback_version),
    )


def _step_software(main_software, execution_software, step_cfg):
    """Resolve step software as Software, SoftwareWithParameters or SoftwareGroup.

    SoftwareWithParameters is duck-typed by the dumper (.software/.parameters),
    so singletons of it must be wrapped in a group for parameters to be written.
    """
    use_main = step_cfg.get('use_main_software', True)
    use_execution = step_cfg.get('use_execution_software', False)

    members = []
    if use_main and main_software is not None:
        members.append(main_software)
    if use_execution and execution_software is not None:
        members.append(execution_software)

    if not members:
        return main_software
    if len(members) == 1 and isinstance(members[0], modelcif.Software):
        return members[0]
    return modelcif.SoftwareGroup(members)

# Some of these parsers should be recombined with utils.py once new generate_report.py refactor merged - KR

def _read_msa_stats(a3m_path):
    """Return ``(num_seqs, alignment_length)`` for the sample's a3m MSA."""
    return (
        metrics_store.read_msa_depth(a3m_path),
        metrics_store.read_msa_length(a3m_path),
    )


def _rank_from_pae_filename(pae_file):
    match = re.search(r'(\d+)_pae\.tsv$', os.path.basename(pae_file))
    return int(match.group(1)) if match else None


def _map_pae_files_to_ranks(pae_files, num_structs):
    """Map PAE files to model ranks by filename, rejecting gaps, duplicates
    and unparseable names.  A single arbitrarily-named file is accepted when
    there is exactly one model."""
    if num_structs == 1 and len(pae_files) == 1:
        return {0: pae_files[0]}
    packed = [p for p in pae_files if str(p).endswith('.npz')]
    if len(packed) == 1 and len(pae_files) == 1:
        # One packed store covers every rank of its sample.
        return {rank: pae_files[0] for rank in range(num_structs)}
    pae_by_rank = {}
    for pae_file in pae_files:
        rank = _rank_from_pae_filename(pae_file)
        if rank is None:
            if num_structs == 1 and len(pae_files) == 1:
                rank = 0
            else:
                raise ValueError(
                    f"Cannot infer model rank from PAE filename: {pae_file}; "
                    "expected '<name>_<rank>_pae.tsv'"
                )
        if rank in pae_by_rank:
            raise ValueError(
                f"Multiple PAE files map to rank {rank}: "
                f"{os.path.basename(pae_by_rank[rank])} and {os.path.basename(pae_file)}"
            )
        pae_by_rank[rank] = pae_file
    expected = set(range(num_structs))
    got = set(pae_by_rank)
    if got != expected:
        raise ValueError(
            f"PAE ranks {sorted(got)} do not match model ranks {sorted(expected)}; "
            f"missing: {sorted(expected - got)}, unexpected: {sorted(got - expected)}"
        )
    return pae_by_rank


def _check_ranked_scores(scores, struct_ranks, label, tsv_file):
    """Explicit missing-scores policy: an empty file means the metric is
    absent for every rank (e.g. monomer runs without ipTM); a partially
    populated file is a rank mismatch and is an error."""
    if not scores:
        print(
            f'No {label} scores found in {tsv_file}; '
            f'omitting {label} QA metrics from all models',
            file=sys.stderr,
        )
        return False
    missing = set(struct_ranks) - set(scores)
    extra = set(scores) - set(struct_ranks)
    if missing or extra:
        raise ValueError(
            f"{label} ranks in {tsv_file} do not match structure ranks; "
            f"missing: {sorted(missing)}, unexpected: {sorted(extra)}"
        )
    return True


def _read_pae_tsv(pae_tsv):
    matrix = []
    with open(pae_tsv) as fh:
        for row in csv.reader(fh, delimiter='\t'):
            if not row:
                continue
            # '# token_chains' metadata rows written by extract_metrics.py
            # describe the PAE token space; the matrix itself has no header
            if row[0].startswith('#'):
                continue
            matrix.append([float(v) for v in row])

    if not matrix:
        raise ValueError(f"Empty PAE file: {pae_tsv}")

    ncols = len(matrix[0])
    if ncols == 0 or any(len(r) != ncols for r in matrix):
        raise ValueError(f"Non-rectangular PAE matrix in {pae_tsv}")

    return matrix


_KNOWN_PROGRAM_MODELS = {
    # Verified against upstream docs/repos: AF2 has recycling and (in its
    # params) template use; AF3 runs template search in its data pipeline
    # (MUSE not documented - do not claim it); ColabFold adds recycling
    # (extra_msgs), templates (mmseqs setup) and amber relaxation.
    'alphafold2':     {'has_recycling': True,  'uses_templates': True},
    'alphafold3':     {'has_recycling': False, 'uses_templates': True},
    'helixfold3':     {'has_recycling': False, 'uses_templates': True},
    'colabfold':      {'has_recycling': True,  'uses_templates': True,
                      'has_relaxation': True},
    'esmfold':        {'has_recycling': True, 'uses_templates': False},
    'boltz':          {'has_recycling': False, 'uses_templates': False},
    'rosettafold2na': {'has_recycling': False, 'uses_templates': False},
    'rosettafold_all_atom': {'has_recycling': False, 'uses_templates': False},
}


# Accepted --param key aliases, mapped to the canonical key written to modelCIF.
_PARAM_KEY_ALIASES = {'use_templates': 'uses_templates'}


def _program_model_params(prog, extra=None):
    """Static model-architecture facts for *prog*; --param (extra) overrides same keys."""
    extra = {_PARAM_KEY_ALIASES.get(k, k): v for k, v in (extra or {}).items()}
    merged = dict(_KNOWN_PROGRAM_MODELS.get(prog.lower(), {}))
    merged.update(extra)
    return merged


def _coerce_param(value):
    """Coerce CLI/YAML strings to the types modelcif.SoftwareParameter accepts."""
    if not isinstance(value, str):
        return value
    low = value.strip().lower()
    if low in ('true', 'yes'):
        return True
    if low in ('false', 'no'):
        return False
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return value


def _read_seed_values(seed_arg, struct_files, num_ranks):
    """Resolve per-rank seed ints from --seed (a rank_N-keyed TSV or an int), else filenames."""
    if seed_arg is not None:
        if os.path.exists(seed_arg):
            seeds = {}
            with open(seed_arg) as fh:
                for row in csv.reader(fh, delimiter='\t'):
                    if len(row) < 2 or row[0].strip().lower() == 'rank':
                        continue
                    rank, value = row[0].strip(), row[1].strip()
                    if not rank.startswith('rank_'):
                        try:
                            rank = f'rank_{int(rank)}'
                        except ValueError:
                            continue
                    try:
                        seeds[rank] = int(value)
                    except ValueError:
                        continue
            return [seeds.get(f'rank_{i}') for i in range(num_ranks)]
        try:
            return [int(seed_arg)] * num_ranks
        except ValueError:
            raise ValueError(f"--seed must be an integer or a *_seed.tsv path, got {seed_arg!r}")
    try:
        from utils import infer_model_seed
    except ImportError:
        return [None] * num_ranks
    return [infer_model_seed(f) for f in struct_files]


# ---------------------------------------------------------------------------
# modelcif Model subclass
# ---------------------------------------------------------------------------

class _StructureModel(modelcif.model.AbInitioModel):
    """Wrap a BioPython structure as a modelCIF AbInitioModel."""

    # While AlphaFold does use templates and MSAs for homology, the deep learning methods are a different approach and *can* be run template and MSA-free
    # I think "ab initio" is still the best fit for the modelCIF class features, and wider support for various EvoFormer base models
    # I was planning to capture MSA, DB, and template in the protocol steps --helped by nextflow-- rather than as an inseparable model attribute.
    # See (to be implemented later) .protoctol.TemplateSearch() and .protocol.CoevolutionMSA() in the modelCIF spec

    def __init__(self, assembly, asym_map, biopython_structure, **kwargs):
        super().__init__(assembly=assembly, **kwargs)
        self._biopy_struct = biopython_structure
        self._asym_map = asym_map  # chain_id -> modelcif.AsymUnit

    # By defining the get_atoms() generator the modelcif library will populate model.atoms cleanly from BioPython structure data
    def get_atoms(self):
        bp_model = next(self._biopy_struct.get_models())
        for chain in bp_model:
            asym = self._asym_map.get(chain.id)
            if asym is None:
                continue
            seq_id = 1
            for res in chain.get_residues():
                if res.id[0] != ' ':   # skip HETATM
                    continue
                for atom in res.get_atoms():
                    elem = (atom.element or atom.name[0]).strip().capitalize()
                    # Remember this is basically BioPython PDB .atom() data -> modelcif.model.Atom, so we have to convert types and rename some fields.
                    yield modelcif.model.Atom(
                        asym_unit=asym,
                        seq_id=seq_id,
                        atom_id=atom.name,
                        type_symbol=elem,
                        x=float(atom.coord[0]),
                        y=float(atom.coord[1]),
                        z=float(atom.coord[2]),
                        het=False,
                        biso=float(atom.bfactor),
                        occupancy=float(atom.occupancy),
                    )
                seq_id += 1


# ---------------------------------------------------------------------------
# Piece together the modelCIF system from the structure and pLDDT data
# ---------------------------------------------------------------------------

def build_modelcif(
    struct_files,
    plddt_by_rank,
    msa_file,
    pae_files,
    pae_embed,
    ptm_by_rank,
    iptm_by_rank,
    name,
    prog,
    chainwise_iptm_by_rank=None,
    chainwise_ipsae_by_rank=None,
    sw_version=None,
    msa_tool=None,
    software_details=None,
    all_structs=None,
    plddt_scale='plddt',
    container_image=None,
    seed_values=None,
    model_params=None,
    template_software=None,
    template_version=None,
    no_template_search=False,
    missing_metrics=None,
):
    """
    Build a modelcif.System from ranked structure files and QA metric .tsv files.

    Parameters
    ----------
    struct_files : list[str]
        Paths to PDB or mmCIF input structures, one per rank in rank order.
        Each file becomes a separate model in the output ModelGroup.
    plddt_by_rank : dict
        Packed pLDDT data for the sample (from the npz store).
    msa_file : str
        Path to the sample's a3m MSA.
    pae_files : list[str]
        Paths to per-rank PAE TSVs exported from the packed store (published
        alongside the ModelCIF as associated files).
    pae_embed : bool
        If True, embed PAE values as local-pairwise QA metrics in the main
        modelCIF. If False, keep PAE as an associated QA metrics file.
    ptm_by_rank : dict
        Packed pTM data for the sample (from the JSONL store).
    iptm_by_rank : dict
        Packed ipTM data for the sample (from the JSONL store).
    chainwise_iptm_by_rank : dict, optional
        Path to *_chainwise_iptm.tsv; for multichain models the diagonal
        (per-chain pTM) is embedded as Feature metrics and off-diagonal
        (interface ipTM) as FeaturePairwise metrics (per #582).
    chainwise_ipsae_by_rank : dict, optional
        Path to *_chainwise_ipsae.tsv; same representation as chainwise_iptm.
    name : str
        Sample / sequence identifier used in titles and file naming.
    prog : str
        Prediction program key (see _SOFTWARE_INFO).
    sw_version : str, optional
        Version string resolved from collected Nextflow version metadata.
    msa_tool : str, optional
        MSA search tool name (e.g. ``'jackhmmer'``, ``'hhblits'``, ``'mmseqs2'``).
        Embedded in the CoevolutionMSA protocol step name.

    Returns
    -------
    modelcif.System
    """
    software_details = software_details or {}
    missing_metrics = set(missing_metrics or ())
    unknown_metrics = missing_metrics - {'msa', 'pae', 'ptm', 'iptm'}
    if unknown_metrics:
        raise ValueError(f'Unknown missing metrics: {sorted(unknown_metrics)}')
    if plddt_scale not in _PLDDT_METRIC_CLASSES:
        raise ValueError(
            f"Unknown plddt_scale '{plddt_scale}'; "
            f"expected one of {sorted(_PLDDT_METRIC_CLASSES)}"
        )
    if all_structs is None:
        all_structs = len(struct_files) > 1

    selected_struct_files = list(struct_files if all_structs else struct_files[:1])
    biopy_structs = []
    for rank, struct_file in enumerate(selected_struct_files):
        try:
            biopy_structs.append(_parse_structure(struct_file))
        except Exception as err:
            raise ValueError(
                f'Could not parse rank_{rank} structure {struct_file!r}; refusing to shift '
                'later model ranks and their metrics'
            ) from err
    if len(biopy_structs) != len(plddt_by_rank):
        raise ValueError(
            f'Expected one pLDDT rank per structure: got {len(biopy_structs)} '
            f'structures and {len(plddt_by_rank)} ranks'
        )
    struct_ranks = list(plddt_by_rank.keys())
    ptm_by_rank = {} if 'ptm' in missing_metrics else (ptm_by_rank or {})
    iptm_by_rank = {} if 'iptm' in missing_metrics else (iptm_by_rank or {})
    has_ptm = (
        'ptm' not in missing_metrics
        and _check_ranked_scores(ptm_by_rank, struct_ranks, 'pTM', 'packed metric store')
    )
    has_iptm = (
        'iptm' not in missing_metrics
        and _check_ranked_scores(iptm_by_rank, struct_ranks, 'ipTM', 'packed metric store')
    )

    # a rank with no usable pairs is as good as absent
    cw_iptm_by_rank = {k: v for k, v in (chainwise_iptm_by_rank or {}).items() if v}
    cw_ipsae_by_rank = {k: v for k, v in (chainwise_ipsae_by_rank or {}).items() if v}
    pae_by_rank = {}
    pae_matrices = {}
    if 'pae' not in missing_metrics:
        pae_by_rank = _map_pae_files_to_ranks(pae_files, len(biopy_structs))
        if pae_embed:
            packed_path = next(
                (p for p in pae_by_rank.values() if str(p).endswith('.npz')), None
            )
            if packed_path is not None:
                members = metrics_store.read_arrays(packed_path)
                pae_matrices = {
                    rank: [list(map(float, row)) for row in members[f'rank_{rank}']]
                    for rank in pae_by_rank
                }
            else:
                pae_matrices = {
                    rank: _read_pae_tsv(path) for rank, path in pae_by_rank.items()
                }
    if 'msa' not in missing_metrics:
        msa_num_seqs, msa_length = _read_msa_stats(msa_file)

    model_details = None
    if prog.lower() == 'esmfold' and 'msa' in missing_metrics:
        model_details = ('ESMFold predicted coordinates directly from the input protein sequence '
                         'without an input multiple sequence alignment or structural templates.')
        if model_params and 'num_recycles' in model_params:
            model_details += f" The prediction used {model_params['num_recycles']} recycles."
        if model_params and 'checkpoint' in model_params:
            model_details += f" Structure checkpoint: {model_params['checkpoint']}."
        if model_params and 'language_model_checkpoint' in model_params:
            model_details += f" Language model checkpoint: {model_params['language_model_checkpoint']}."
    system = modelcif.System(title=f'{name} predicted by {prog}', model_details=model_details)

    # ---- Entities & AsymUnits -------------------------------------------
    # Derived from rank_0; all ranked structures share the same target sequence
    # so entities and asym units are identical across ranks.
    bp_model_0 = next(biopy_structs[0].get_models())
    seen_seqs = {}   # sequence -> modelcif.Entity
    asym_map = {}    # chain_id -> modelcif.AsymUnit

    for chain in bp_model_0:
        seq = _chain_sequence(chain)
        if not seq:
            continue
        entity = seen_seqs.get(seq)
        if entity is None:
            entity = modelcif.Entity(seq, description=name)
            system.entities.append(entity)
            seen_seqs[seq] = entity
        asym = modelcif.AsymUnit(entity, details=f'chain {chain.id}', id=chain.id)
        system.asym_units.append(asym)
        asym_map[chain.id] = asym

    if not asym_map:
        raise ValueError(
            f'No standard polymer residues found in {selected_struct_files[0]}. '
            'Cannot build modelCIF system.'
        )

    assembly = modelcif.Assembly(list(asym_map.values()), name='Modelled assembly')

    # ---- Software -------------------------------------------------------
    info = _SOFTWARE_INFO.get(prog.lower())
    if info:
        sw_name, sw_location, sw_classification = info
    else:
        sw_name           = prog
        sw_location       = 'unknown'
        sw_classification = 'protein structure prediction'

    details_defaults = software_details.get('defaults', {})
    details_programs = software_details.get('programs', {})
    details_for_prog = details_programs.get(prog.lower(), {})

    modeling_sw_cfg = _deep_merge_dict(
        details_defaults.get('modeling_software', {}),
        details_for_prog.get('modeling_software', {}),
    )
    execution_sw_cfg = _deep_merge_dict(
        details_defaults.get('execution_software', {}),
        details_for_prog.get('execution_software', {}),
    )
    protocol_cfg = _deep_merge_dict(
        details_defaults.get('protocol', {}),
        details_for_prog.get('protocol', {}),
    )

    software = _software_from_spec(
        modeling_sw_cfg,
        fallback_name=sw_name,
        fallback_location=sw_location,
        fallback_classification=sw_classification,
        fallback_description=f'{sw_name} structure prediction',
        fallback_version=sw_version,
    )
    system.software.append(software)

    execution_software = None
    if execution_sw_cfg.get('enabled', False):
        execution_software = _software_from_spec(
            execution_sw_cfg,
            fallback_name='Workflow execution engine',
            fallback_location='unknown',
            fallback_classification='workflow management',
            fallback_description='Workflow execution environment',
            fallback_version=None,
        )
        system.software.append(execution_software)

    # ---- pLDDT QA metric class ------------------------------------------
    plddt_base = _PLDDT_METRIC_CLASSES[plddt_scale]

    class LocalPLDDT(modelcif.qa_metric.Local, plddt_base):
        __doc__ = ("Per-residue mean of ESMFold per-atom predicted lDDT scores "
                   "(all-atom, [0,100]); stored in the source PDB B-factor field."
                   if prog.lower() == 'esmfold' else
                   f"Per-residue pLDDT ({plddt_scale}) as emitted by the prediction software.")

    LocalPLDDT.software = software

    class GlobalPTM(modelcif.qa_metric.Global, modelcif.qa_metric.PTM):
        """Predicted TM-score for the full model in [0,1]."""

    GlobalPTM.software = software

    class GlobalIpTM(modelcif.qa_metric.Global, modelcif.qa_metric.IpTM):
        """Predicted interface TM-score for multichain complexes in [0,1]."""

    GlobalIpTM.software = software

    class LocalPairwisePAE(modelcif.qa_metric.LocalPairwise, modelcif.qa_metric.PAE):
        """Predicted aligned error between residue pairs."""

    LocalPairwisePAE.software = software

    class ChainPTM(modelcif.qa_metric.Feature, modelcif.qa_metric.PTM):
        """pTM restricted to a single chain (diagonal of the chain-pair matrix)."""

    ChainPTM.software = software

    class ChainIpTM(modelcif.qa_metric.FeaturePairwise, modelcif.qa_metric.IpTM):
        """Interface ipTM between two chains (off-diagonal of the chain-pair matrix)."""

    ChainIpTM.software = software

    class ChainIPSAE(modelcif.qa_metric.FeaturePairwise, modelcif.qa_metric.NormalizedScore):
        """Interface ipSAE between two chains (from colabfold's native interface scores)."""

    ChainIPSAE.software = software


    # ---- Software parameters: container image (#590), seed, model params --
    # modelcif only writes _ma_software_parameter for SoftwareWithParameters
    # discovered inside a SoftwareGroup (System._before_write flattens bare
    # ones; QA metrics still reference the plain Software).
    params = []
    if container_image:
        params.append(modelcif.SoftwareParameter(
            'container_image', container_image,
            'Container image the prediction was run in'))
    uniq_seeds = sorted({s for s in (seed_values or []) if s is not None})
    if len(uniq_seeds) == 1:
        params.append(modelcif.SoftwareParameter(
            'seed', uniq_seeds[0], 'Random seed for the prediction run'))
    for key, value in _program_model_params(prog, model_params).items():
        params.append(modelcif.SoftwareParameter(key, _coerce_param(value),
                                                 f'{sw_name} model parameter'))
    parameterized_software = None
    if params:
        parameterized_software = modelcif.SoftwareGroup(
            [modelcif.SoftwareWithParameters(software, params)])
        system.software_groups.append(parameterized_software)

    # ---- One model per ranked structure ---------------------------------
    # Rank mapping is positional and deliberately fail-fast so a bad rank
    # cannot relabel later structures and metrics.
    models = []
    for idx, biopy_struct in enumerate(biopy_structs):
        rank_key = f'rank_{idx}'
        plddt_values = plddt_by_rank.get(rank_key)
        if plddt_values is None:
            raise ValueError(f'Missing {rank_key} pLDDT values in the packed pLDDT data')
        bp_model_i = next(biopy_struct.get_models())
        # The packed pLDDT columns carry one value per residue of the
        # predicted structure in file order - polymer residues and HETATM
        # ligands alike, exactly like the legacy pLDDT TSV writer. Walk the
        # model's residues consuming one value each, so a polymer residue
        # picks up its own value even when ligand residues sit between
        # chains; only polymer residues are assigned (ModelCIF carries no
        # modelled confidence for ligands).
        residues = [res for chain in bp_model_i for res in chain.get_residues()]
        if len(plddt_values) != len(residues):
            raise ValueError(
                f'{rank_key}: expected {len(residues)} pLDDT values (one per residue), got {len(plddt_values)}'
            )
        residue_values = iter(zip(residues, plddt_values))
        model = _StructureModel(
            assembly=assembly,
            asym_map=asym_map,
            biopython_structure=biopy_struct,
            name=f'{name} {rank_key}',
        )

        plddt_iter = residue_values
        model_residues = []
        for chain in bp_model_i:
            asym = asym_map.get(chain.id)
            if asym is None:
                # Unmapped chains still occupy positions in the pLDDT
                # column; consume their values to keep the alignment.
                for _ in chain.get_residues():
                    next(plddt_iter)
                continue
            seq_id = 1
            for res in chain.get_residues():
                _residue, plddt_value = next(plddt_iter)
                if res.id[0] != ' ':
                    continue
                residue = asym.residue(seq_id)
                model_residues.append(residue)
                model.qa_metrics.append(LocalPLDDT(residue, plddt_value))
                seq_id += 1
        try:
            next(plddt_iter)
        except StopIteration:
            pass
        else:
            raise ValueError(
                f'Too many pLDDT values for {rank_key} in the packed pLDDT data; '
                f'the structure has {len(model_residues)} standard polymer residues'
            )

        if pae_embed and 'pae' not in missing_metrics:
            pae_matrix = pae_matrices[idx]

            num_res = len(model_residues)
            if (len(pae_matrix) != num_res
                    or any(len(row) != num_res for row in pae_matrix)):
                raise ValueError(
                    f"PAE matrix shape {len(pae_matrix)}x{len(pae_matrix[0])} does not match "
                    f"the model residue count ({num_res}) for {rank_key}"
                )

            for i, residue_i in enumerate(model_residues):
                for j, residue_j in enumerate(model_residues):
                    model.qa_metrics.append(
                        LocalPairwisePAE(residue_i, residue_j, pae_matrix[i][j])
                    )

        if has_ptm:
            model.qa_metrics.append(GlobalPTM(ptm_by_rank[rank_key]))
        if has_iptm:
            model.qa_metrics.append(GlobalIpTM(iptm_by_rank[rank_key]))

        # Chain-wise metrics: only for genuine multichain models (>= 2 asym
        # units); monomer chainwise files add nothing beyond the global
        # scores already emitted (#582: embed when representable).
        if len(asym_map) >= 2:
            # One EntityInstanceFeature per chain of THIS model; the manual
            # _all_features tuple works around python-modelcif#21 (the dumper
            # only discovers features via modelcif.qa_metric.*._all_features).
            chain_feats = {}
            for cid, asym in asym_map.items():
                inst = modelcif.EntityInstanceFeature([asym])
                inst._all_features = (inst,)
                chain_feats[cid] = inst
            for d, feat_cls, pair_cls in (
                    (cw_iptm_by_rank.get(rank_key, {}), ChainPTM, ChainIpTM),
                    (cw_ipsae_by_rank.get(rank_key, {}), None, ChainIPSAE)):
                for (ca, cb), value in d.items():
                    fa = chain_feats.get(ca)
                    fb = chain_feats.get(cb)
                    if fa is None or fb is None:
                        continue
                    if ca == cb:
                        if feat_cls is not None:
                            model.qa_metrics.append(feat_cls(fa, value))
                    else:
                        model.qa_metrics.append(pair_cls(fa, fb, value))

        models.append(model)

    # ---- Random seed(s) (#588) -------------------------------------------
    # seed_values[i] is the seed behind rank_i (None entries are skipped).
    # Multi-seed programs (e.g. alphafold3 seed x sample grids) get one
    # 'seed' shown per model via the model name (ChimeraX model header;
    # a per-model category would need a patched dumper). Single-seed runs
    # are covered by the shared software parameter above.
    if seed_values and len(struct_files) == len(seed_values):
        for model, seed in zip(models, seed_values):
            if seed is not None:
                model.name = f'{model.name} seed {seed}'

    # One model per inference in a single ModelGroup: distinct ordinal_id and
    # pdbx_model_number per model (verified, modelcif 1.7), so ChimeraX opens
    # them as separate #X.Y models sharing protocol/software metadata.
    model_group = modelcif.model.ModelGroup(models, name='All models')
    system.model_groups.append(model_group)

    # ---- Protocol -------------------------------------------------------
    protocol = modelcif.protocol.Protocol()

    msa_step_cfg = protocol_cfg.get('msa_step', {})
    modeling_step_cfg = protocol_cfg.get('modeling_step', {})
    template_search_cfg = None if no_template_search else protocol_cfg.get('template_search_step')

    # Optional template search step (e.g. AF2/AF3-family programs):
    # sequence database -> templates, sitting upstream of the coevolution MSA.
    msa_input_data = modelcif.data.DataGroup(list(seen_seqs.values()))
    if template_search_cfg:
        template_data = modelcif.data.Data(
            'Templates',
            details=template_search_cfg.get('details', 'Sequence database templates'),
        )
        system.data.append(template_data)
        # Attribute the step to the tool that actually searched templates
        # (#579): YAML template_search_software.name (or the topic: channel
        # emission passed via --template_software); fall back to the modeling
        # software group when the tool is unknown.
        tpl_sw_cfg = template_search_cfg.get('template_search_software', {})
        tpl_tool = (tpl_sw_cfg.get('name') or template_software or '').lower()
        if tpl_tool in _TEMPLATE_SEARCH_TOOLS:
            name, loc, cls = _TEMPLATE_SEARCH_TOOLS[tpl_tool]
            tpl_software = modelcif.Software(
                name=tpl_sw_cfg.get('name_display', name),
                classification=tpl_sw_cfg.get('classification', cls),
                description=tpl_sw_cfg.get('description', f'{name} template/sequence search'),
                location=tpl_sw_cfg.get('location', loc),
                type=tpl_sw_cfg.get('type', 'program'),
                version=tpl_sw_cfg.get('version') or template_version,
            )
            system.software.append(tpl_software)
            tpl_step_sw = _step_software(tpl_software, execution_software, dict(
                template_search_cfg, use_main_software=True))
        else:
            tpl_step_sw = _step_software(software, execution_software, template_search_cfg)
        template_search = modelcif.protocol.TemplateSearchStep(
            input_data=msa_input_data,
            output_data=template_data,
            name=template_search_cfg.get('name', 'template search'),
            details=template_search_cfg.get('step_details'),
            software=tpl_step_sw,
        )
        protocol.steps.append(template_search)

    modeling_input = msa_input_data
    if 'msa' not in missing_metrics:
        msa_data = modelcif.data.Data(
            'Coevolution MSA',
            details=f'{msa_num_seqs} sequences, {msa_length} columns',
        )
        system.data.append(msa_data)
        msa_step = modelcif.protocol.CoevolutionMSAStep(
            input_data=msa_input_data,
            output_data=msa_data,
            name=msa_step_cfg.get('name', msa_tool),
            details=msa_step_cfg.get('details'),
            software=_step_software(software, execution_software, msa_step_cfg),
        )
        protocol.steps.append(msa_step)
        modeling_input = msa_data

    # The modeling step consumes an MSA when one was used, otherwise the target sequence.
    step = modelcif.protocol.ModelingStep(
        input_data=modeling_input,
        output_data=modelcif.data.DataGroup(models),
        name=modeling_step_cfg.get('name', 'Structure prediction'),
        details=modeling_step_cfg.get('details') or model_details,
        software=(parameterized_software if prog.lower() == 'esmfold' and parameterized_software
                  else _step_software(software, execution_software, modeling_step_cfg)),
    )
    protocol.steps.append(step)
    system.protocols.append(protocol)

    if not pae_embed and 'pae' not in missing_metrics:
        associated_files = []
        for rank in sorted(pae_by_rank):
            pae_data = modelcif.data.Data(
                f'Predicted aligned error matrix (rank_{rank})',
                details=('ESMFold predicted aligned error matrix from the inference output'
                         if prog.lower() == 'esmfold' else
                         'Predicted aligned error (PAE) matrix for this rank, from the packed inference metric store'),
            )
            system.data.append(pae_data)
            associated_files.append(
                modelcif.associated.File(
                    path=os.path.join('pae', os.path.basename(pae_by_rank[rank])),
                    details=f'Predicted aligned error (PAE) matrix for rank_{rank}',
                    data=pae_data,
                )
            )
        system.repositories.append(
            modelcif.associated.Repository(url_root=None, files=associated_files)
        )

    return system


def parse_args(args=None):
    parser = argparse.ArgumentParser(
        description='Assemble ModelCIF files for a batch of samples from the packed metric stores.'
    )
    parser.add_argument('--manifest', required=True,
                        help='TSV: sample_id, packed scalars store, packed arrays store')
    parser.add_argument('--struct-ext', dest='struct_ext', default='cif', choices=['cif', 'pdb'])
    parser.add_argument('--prog', required=True)
    parser.add_argument('--msa_tool', default=None, help='MSA search tool used (e.g. jackhmmer, hhblits, mmseqs2). Embedded in the CoevolutionMSA protocol step.')
    parser.add_argument('--versions_yml', default=None, help='YAML file containing collected Nextflow software versions.')
    parser.add_argument('--software_details', default=None, help='Optional path to DUMMY YAML file for software + protocol step metadata -- pre-wiring into upstream logic.')
    parser.add_argument('--write_binary', action='store_true', help='Write BinaryCIF (.bcif) output instead of text mmCIF. Requires the msgpack package.')
    parser.add_argument('--pae-embed', action='store_true', help='Embed PAE as local-pairwise QA metrics in the primary modelCIF instead of as an associated file.')
    parser.add_argument('--plddt-scale', choices=sorted(_PLDDT_METRIC_CLASSES), default='plddt',
                        help="Declared metric type of the pLDDT values (no rescaling is performed): "
                             "'plddt' = lDDT-CA in [0,100] (default), 'plddt01' = lDDT-CA in [0,1], "
                             "'plddt-allatom' = all-atom lDDT in [0,100], 'plddt-allatom01' = all-atom lDDT in [0,1].")
    parser.add_argument('--param', action='append', default=[], metavar='KEY=VALUE',
                        help='Extra model parameter(s) embedded as SoftwareParameters on the modeling '
                             'software (e.g. --param use_templates=true --param model_preset=monomer_ptm). '
                             'Overrides built-in per-program facts with the same key.')
    parser.add_argument('--template_software', default=None,
                        help='Tool that performed the template search (e.g. hhsearch, mmseqs2); '
                             'attributed to the TemplateSearchStep. Matches the topic: '
                             'versions emission pattern val("template_search"), val(tool).')
    parser.add_argument('--template_version', default=None,
                        help='Version of --template_software, from the run module topic: channel.')
    parser.add_argument('--no-template-search', action='store_true',
                        help='Suppress the configured TemplateSearchStep (for fixtures or workflows without template search).')
    parser.add_argument('--seed', default=None,
                        help='Inference seed: a rank_N-keyed TSV or a plain integer. Falls back to inferring seeds from structure filenames.')
    parser.add_argument('--container_image', default=None,
                        help='Container image the prediction ran in; embedded as Software custom metadata.')
    return parser.parse_args(args)


def _parsed_metrics_for_sample(sample_id, scalars_path, arrays_path):
    """Derive per-rank metric data for one sample from the packed stores.

    Returns (plddt_by_rank, ptm_by_rank, iptm_by_rank, chainwise_iptm,
    chainwise_ipsae, pae_files). PAE matrices are exported as TSVs under
    pae/ -- they are published alongside the ModelCIF as associated files.
    """
    import extract_metrics  # staged alongside by Nextflow

    structs = extract_metrics.sort_paths_by_rank(glob.glob(f'{sample_id}_rank_*.{_struct_ext}'))
    if not structs:
        raise ValueError(f'No ranked structures staged for {sample_id}')

    scalar_records = list(metrics_store.read_scalars(scalars_path))
    plddt_by_rank, ptm_by_rank, iptm_by_rank = {}, {}, {}
    chainwise_iptm, chainwise_ipsae = {}, {}
    structure_only = False
    for record in scalar_records:
        if record['sample_id'] != sample_id:
            continue
        metric, rank = record['metric'], record['rank']
        label = f'rank_{rank}'
        if metric == 'plddt_structure_only':
            if record['value']:
                structure_only = True
        elif metric == 'ptm':
            ptm_by_rank[label] = float(record['value'])
        elif metric == 'iptm':
            iptm_by_rank[label] = float(record['value'])
        elif metric == 'chainwise_iptm':
            pair = tuple(record['chain_pair'].split(':', 1))
            chainwise_iptm.setdefault(label, {})[pair] = float(record['value'])
        elif metric == 'chainwise_ipsae':
            pair = tuple(record['chain_pair'].split(':', 1))
            chainwise_ipsae.setdefault(label, {})[pair] = float(record['value'])
    if structure_only:
        raise ValueError(
            f'{sample_id}: structure-only prediction (no confidence head); '
            'ModelCIF assembly requires pLDDT values'
        )

    # build_modelcif maps ranks positionally (rank_0 = first ranked
    # structure), so re-key the store ranks in rank order.
    # Re-key scalar ranks positionally to match the structure ordering used
    # by build_modelcif (rank_0 = first ranked structure).
    def _rekey_positional(rank_dict):
        ordered = sorted(rank_dict.items(), key=lambda kv: int(kv[0].split('_', 1)[1]))
        return {f'rank_{i}': value for i, (_label, value) in enumerate(ordered)}

    ptm_by_rank = _rekey_positional(ptm_by_rank)
    iptm_by_rank = _rekey_positional(iptm_by_rank)
    chainwise_iptm = _rekey_positional(chainwise_iptm)
    chainwise_ipsae = _rekey_positional(chainwise_ipsae)

    pae_files = []
    os.makedirs('pae', exist_ok=True)
    with metrics_store.ArrayStore(arrays_path) as store:
        for position, rank in enumerate(store.ranks(sample_id, 'plddt')):
            plddt_by_rank[f'rank_{position}'] = [float(v) for v in store.get(sample_id, rank, 'plddt')]
        pae_ranks = store.ranks(sample_id, 'pae')
        if pae_ranks:
            # Export the sample's PAE matrices as one packed store per
            # sample (rank-keyed members) rather than instantiating one
            # TSV per rank; the packed file stays the associated PAE
            # artefact of every model it covers.
            packed_path = f'pae/{sample_id}_pae.npz'
            metrics_store.write_arrays(
                packed_path,
                {f'rank_{position}': store.get(sample_id, rank, 'pae')
                 for position, rank in enumerate(pae_ranks)},
            )
            pae_files.append(packed_path)

    return structs, plddt_by_rank, ptm_by_rank, iptm_by_rank, chainwise_iptm, chainwise_ipsae, pae_files


def main(args=None):
    args = parse_args(args)

    global _struct_ext
    _struct_ext = args.struct_ext

    if args.write_binary:
        import msgpack  # Only required when writing BinaryCIF; not a hard dependency otherwise.

    sw_version = _read_sw_version(args.versions_yml, args.prog)
    software_details = _read_software_details_yml(args.software_details)
    msa_tool = None if args.msa_tool in (None, 'None') else args.msa_tool
    container_image = None if args.container_image in (None, 'None', 'null') else args.container_image
    seed_arg = None if args.seed in (None, 'None', 'null') else args.seed
    extra_params = {}
    for item in args.param:
        if '=' not in item:
            raise ValueError(f"--param expects KEY=VALUE, got {item!r}")
        key, _, value = item.partition('=')
        extra_params[key.strip()] = _coerce_param(value)

    with open(args.manifest) as fh:
        rows = [line.rstrip('\n').split('\t') for line in fh if line.strip()]

    for fields in rows:
        if len(fields) != 4:
            raise ValueError(f'Malformed manifest line: {fields!r}')
        sample_id, scalars_path, arrays_path, file_tag = fields

        structs, plddt_by_rank, ptm_by_rank, iptm_by_rank, chainwise_iptm, chainwise_ipsae, pae_files = \
            _parsed_metrics_for_sample(sample_id, scalars_path, arrays_path)

        missing_metrics = set()
        if not pae_files:
            missing_metrics.add('pae')

        seed_values = _read_seed_values(seed_arg, structs, len(structs))
        system = build_modelcif(
            plddt_scale=args.plddt_scale,
            container_image=container_image,
            seed_values=seed_values,
            chainwise_iptm_by_rank=chainwise_iptm,
            chainwise_ipsae_by_rank=chainwise_ipsae,
            model_params=extra_params,
            template_software=None if args.template_software in (None, 'None') else args.template_software,
            template_version=None if args.template_version in (None, 'None') else args.template_version,
            no_template_search=args.no_template_search,
            missing_metrics=missing_metrics,
            struct_files=structs,
            all_structs=len(structs) > 1,
            plddt_by_rank=plddt_by_rank,
            msa_file=f'{sample_id}.a3m',
            pae_files=pae_files,
            pae_embed=args.pae_embed,
            ptm_by_rank=ptm_by_rank,
            iptm_by_rank=iptm_by_rank,
            name=sample_id,
            prog=args.prog,
            sw_version=sw_version,
            msa_tool=msa_tool,
            software_details=software_details,
        )

        if args.write_binary:
            output_file = f'{sample_id}_{file_tag}.bcif'
            open_mode, fmt = 'wb', 'BCIF'
        else:
            output_file = f'{sample_id}_{file_tag}.mmcif'
            open_mode, fmt = 'w', 'mmCIF'
        with open(output_file, open_mode) as fh:
            modelcif.dumper.write(fh, [system], format=fmt)
        print(f'Written: {output_file}', file=sys.stderr)

    print(f'populate_modelcif: assembled {len(rows)} ModelCIF file(s)', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
