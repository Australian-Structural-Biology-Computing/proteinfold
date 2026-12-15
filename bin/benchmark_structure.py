#!/usr/bin/env python3
"""Score the model-selected structure on shared, coordinate-resolved protein residues."""

import argparse
import base64
import hashlib
import json
import math
import subprocess
import tempfile
from pathlib import Path

from ost import io


def load_protein(path):
    try:
        structure = io.LoadPDB(str(path)) if path.suffix.lower() == ".pdb" else io.LoadMMCIF(str(path))
    except Exception as error:
        # OST's C++ parsers also raise plain Exception for malformed mmCIF.
        # Normalize parser errors here so evaluation can retain the prediction
        # and report an invalid input without masking errors elsewhere.
        raise ValueError(f"Could not parse structure '{path.name}': {error}") from error
    return structure, structure.Select('peptide=true'), structure.Select('nucleotide=true')


def residue_key(residue):
    insertion = residue.number.ins_code.strip().replace('\x00', '')
    return f'{residue.chain.name}.{residue.number.num}.{insertion}'


def compare(model, reference, output, scores=False):
    command = ['ost', 'compare-structures', '-m', str(model), '-r', str(reference),
               '--enforce-consistency', '--dump-aligned-residues', '-o', str(output)]
    if scores:
        command += ['--lddt', '--tm-score']
    subprocess.run(command, check=True)
    data = json.loads(output.read_text())
    if data.get('status') != 'SUCCESS':
        raise ValueError(f"OpenStructure comparison failed: {data.get('traceback', data)}")
    if len(data['chain_mapping']) != 1:
        raise ValueError('OpenStructure could not uniquely map the single protein chains')
    return data


def make_mask(model, reference, alignment):
    """Use OST's sequence correspondence, not a structural fit, to select residues."""
    residues = {
        'model': {residue_key(r): r for r in model.residues},
        'reference': {residue_key(r): r for r in reference.residues},
    }
    pairs = []
    for mapping in alignment['aligned_residues']:
        left, right = mapping['reference'], mapping['model']
        if len(left['residues']) != len(right['residues']):
            raise ValueError('Unequal aligned residue lists')
        for ref, mdl in zip(left['residues'], right['residues']):
            if not ref or not mdl or ref.get('olc') == '-' or mdl.get('olc') == '-':
                continue
            ref_key = f"{left['chain']}.{ref['num']}"
            mdl_key = f"{right['chain']}.{mdl['num']}"
            if ref_key not in residues['reference'] or mdl_key not in residues['model']:
                raise ValueError('Alignment contains an unknown residue')
            if (residues['reference'][ref_key].FindAtom('CA').IsValid() and
                    residues['model'][mdl_key].FindAtom('CA').IsValid()):
                pairs.append({'reference': ref_key, 'model': mdl_key})
    if not pairs:
        raise ValueError('No shared resolved residues with CA coordinates')
    mask = {'included_pairs': pairs}
    views = {}
    for side, entity in [('model', model), ('reference', reference)]:
        included = {pair[side] for pair in pairs}
        mask[f'excluded_{side}_residues'] = sorted(set(residues[side]) - included)
        view = entity.CreateEmptyView()
        for key, residue in residues[side].items():
            if key in included:
                view.AddResidue(residue, True)
        views[side] = view
    return mask, views


def evaluate(model_path, reference_path):
    result = {
        'schema_version': 2, 'execution_status': 'success', 'evaluation_status': 'unreliable_prediction',
        'failure_reason': None, 'scoring_scope': 'single_chain', 'lddt': None, 'tm_score': None,
        'mask_policy': 'shared_sequence_aligned_residues_with_CA',
    }
    try:
        for side, path in [('model', model_path), ('reference', reference_path)]:
            result[f'{side}_sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
        model_entity, model, model_nuc = load_protein(model_path)
        reference_entity, reference, reference_nuc = load_protein(reference_path)
        result.update(model_residues=len(model.residues), reference_residues=len(reference.residues),
                      model_chain_count=len(model.chains), reference_chain_count=len(reference.chains))
        if len(model.chains) != 1 or len(reference.chains) != 1 or len(model_nuc.residues) or len(reference_nuc.residues):
            result.update(evaluation_status='unsupported',
                          failure_reason='only_single_protein_chain_supported', scored_residues=0)
            return result
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            alignment = compare(model_path, reference_path, root / 'alignment.json')
            result['input_alignment'] = alignment
            result['ost_version'] = alignment.get('ost_version')
            mask, views = make_mask(model, reference, alignment)
            result['residue_mask'] = mask
            result['mask_sha256'] = hashlib.sha256(json.dumps(mask, sort_keys=True).encode()).hexdigest()
            count = len(mask['included_pairs'])
            result.update(scored_residues=count, reference_coverage=count / len(reference.residues),
                          model_coverage=count / len(model.residues))
            for side in ('model', 'reference'):
                io.SavePDB(views[side], str(root / f'{side}.pdb'))
            data = compare(root / 'model.pdb', root / 'reference.pdb', root / 'scores.json', scores=True)
        if data.get('usalign_mapping') != data['chain_mapping']:
            raise ValueError('OpenStructure and US-align produced different chain mappings')
        for metric in ('lddt', 'tm_score'):
            score = data.get(metric)
            if isinstance(score, bool) or not isinstance(score, (int, float)) or not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError(f'OpenStructure returned an invalid {metric}: {score!r}')
        result.update(data)
        result.update(evaluation_status='scored', failure_reason=None)
    except (subprocess.CalledProcessError, OSError) as error:
        result.update(evaluation_status='evaluation_failure', failure_reason=str(error))
    except (ValueError, RuntimeError, KeyError, TypeError) as error:
        result.update(evaluation_status='unreliable_prediction', failure_reason=str(error))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument('--metadata-base64', default='e30=')
    args = parser.parse_args()

    metadata = json.loads(base64.b64decode(args.metadata_base64))
    result = evaluate(args.model, args.reference)
    result['configuration'] = metadata
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == "__main__":
    main()
