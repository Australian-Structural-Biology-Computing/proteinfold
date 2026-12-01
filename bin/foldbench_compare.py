#!/usr/bin/env python3
"""Score existing predictions with FoldBench and compare them with Tamarind's tb1 grid."""

import argparse
import csv
import hashlib
import html
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen


FOLDBENCH_REVISION = '4273f6877d82bd0b2fa476d1b2f34d121cbccc70'
OST_VERSION = '2.11.1'
MIN_PYTHON = (3, 10)
BOARD_URL = 'https://app.tamarind.bio/benchmarks?b=tb1'
DATA_URL = 'https://app.tamarind.bio/api/benchmarks/data?benchmark=tb1&file='
TASKS = {
    'PP': 'interface_protein_protein',
    'AbAg': 'interface_antibody_antigen',
    'PL': 'interface_protein_ligand',
}
SAFE_NAME = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_.-]*$')


def read_csv(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, columns):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def finite(value):
    try:
        number = float(value)
    except (ValueError, TypeError):
        return None
    return number if math.isfinite(number) else None


def safe_name(value):
    if not SAFE_NAME.fullmatch(value):
        raise ValueError('Invalid identifier: {!r}'.format(value))
    return value


def interface_key(row):
    """Keep full assembly IDs here; never collapse multiple assemblies to a PDB ID."""
    return (row['pdb_id'], *sorted((row.get('interface_chain_id_1', row.get('native_chain_id_1')),
                                  row.get('interface_chain_id_2', row.get('native_chain_id_2')))))


def board_key(row):
    return (row['pdbId'].upper(), *sorted(row['chains']))


def match_targets(targets_dir, reference_dir):
    board = read_json(reference_dir / 'targets.json')['targets']
    result = {}
    for task, stem in TASKS.items():
        official = read_csv(targets_dir / (stem + '.csv'))
        lookup = defaultdict(list)
        for row in official:
            key = interface_key(row)
            lookup[(key[0].split('-assembly')[0].upper(), *key[1:])].append(row)
        matched = []
        matched_interfaces = set()
        for entry in board:
            if entry['task'] != task:
                continue
            candidates = lookup[board_key(entry)]
            if len(candidates) != 1:
                raise ValueError('Board interface {} has {} FoldBench matches; provide unambiguous manifests'.format(
                    entry['iid'], len(candidates)))
            official_identity = interface_key(candidates[0])
            if official_identity in matched_interfaces:
                raise ValueError('Multiple board interfaces map to FoldBench interface {}'.format(
                    official_identity))
            matched_interfaces.add(official_identity)
            matched.append(dict(candidates[0], iid=entry['iid']))
        if len({row['iid'] for row in matched}) != len(matched):
            raise ValueError('Duplicate board interfaces for ' + task)
        result[task] = matched
    return result


def load_predictions(path, target_ids):
    rows = read_csv(path)
    required = {'model', 'pdb_id', 'seed', 'sample', 'ranking_score', 'prediction_path'}
    if not rows or not required.issubset(rows[0]):
        raise ValueError('Prediction CSV requires columns: ' + ','.join(sorted(required)))
    seen = set()
    for row in rows:
        for column in ('model', 'pdb_id', 'seed', 'sample'):
            safe_name(row[column])
        identity = tuple(row[column] for column in ('model', 'pdb_id', 'seed', 'sample'))
        if identity in seen:
            raise ValueError('Duplicate prediction: ' + str(identity))
        seen.add(identity)
        if row['pdb_id'] not in target_ids:
            raise ValueError('Prediction has no matching board target: ' + row['pdb_id'])
        if finite(row['ranking_score']) is None:
            raise ValueError('Non-finite ranking score for ' + str(identity))
        prediction = Path(row['prediction_path'])
        if not prediction.is_absolute():
            prediction = path.parent / prediction
        prediction = prediction.resolve()
        if not prediction.is_file():
            raise ValueError('Prediction file does not exist: ' + str(prediction))
        row['prediction_path'] = str(prediction)
        row['prediction_sha256'] = sha256(prediction)
    return rows


def fetch_reference(args):
    args.output_dir.mkdir(parents=True, exist_ok=False)
    sources = {}
    for name in ('aggregate', 'models', 'per_target', 'targets'):
        url = DATA_URL + name
        with urlopen(url, timeout=60) as response:
            data = response.read()
        json.loads(data)
        path = args.output_dir / (name + '.json')
        path.write_bytes(data)
        sources[name] = {'url': url, 'sha256': sha256(path)}
    write_json(args.output_dir / 'source.json', {
        'board_url': BOARD_URL, 'retrieved_at': datetime.now(timezone.utc).isoformat(), 'files': sources,
    })


def evaluate_official(args):
    """Call the official functions, including FoldBench's bundled DockQv2, with bounded workers."""
    import pandas as pd
    sys.path.insert(0, str(args.foldbench_dir))
    from evaluation import eval_by_ost
    from evaluation.eval_by_ost import ost_get_result

    predictions = pd.read_csv(args.predictions, dtype=str, keep_default_na=False)
    for stem in TASKS.values():
        targets = pd.read_csv(args.targets_dir / (stem + '.csv'), dtype=str, keep_default_na=False)
        # Missing predictions remain in our manifest/report, rather than becoming NaN paths upstream.
        targets = targets.merge(predictions, on='pdb_id', how='inner')
        if targets.empty:
            continue
        # The official evaluator names detail files by prediction, not interface.
        # Multiple interfaces of one prediction must not write that JSON concurrently.
        unique_predictions = targets.drop_duplicates(['pdb_id', 'seed', 'sample'])
        eval_by_ost(unique_predictions, stem, str(args.output_dir), str(args.ground_truth_dir), max_workers=args.workers)
        mode = 'ligand' if stem == TASKS['PL'] else 'structure'
        results = [ost_get_result((row, str(args.ground_truth_dir),
                                  str(args.output_dir / 'detail'), mode))
                   for _, row in targets.iterrows()]
        pd.DataFrame([row for row in results if isinstance(row, dict)]).to_csv(
            args.output_dir / 'raw' / (stem + '_ost.csv'), index=False)


def score(args):
    revision = subprocess.check_output(
        ['git', '-C', str(args.foldbench_dir), 'rev-parse', 'HEAD'], text=True).strip()
    if revision != FOLDBENCH_REVISION:
        raise ValueError('Use FoldBench revision ' + FOLDBENCH_REVISION)
    # Modified scorer files would invalidate the recorded revision.
    changed = subprocess.check_output(
        ['git', '-C', str(args.foldbench_dir), 'status', '--porcelain', '--untracked-files=no'], text=True)
    if changed.strip():
        raise ValueError('FoldBench checkout has modified tracked files')
    version_text = subprocess.check_output(['ost', '--version'], text=True).strip()
    match = re.search(r'\b(\d+\.\d+\.\d+)\b', version_text)
    version = match.group(1) if match else version_text
    if version != OST_VERSION and not args.allow_version_mismatch:
        raise ValueError('Tamarind tb1 uses OpenStructure {}; found {}. '
                         'Use --allow-version-mismatch only for an explicitly labelled smoke test'.format(OST_VERSION, version))
    targets = match_targets(args.targets_dir, args.reference_dir)
    target_ids = {row['pdb_id'] for rows in targets.values() for row in rows}
    predictions = load_predictions(args.predictions, target_ids)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    if not predictions:
        raise ValueError('Prediction manifest contains no prediction rows')
    write_csv(args.output_dir / 'predictions.csv', predictions, list(predictions[0]))
    target_dir = args.output_dir / 'targets'
    target_dir.mkdir()
    for task, rows in targets.items():
        columns = list(rows[0]) if rows else ['pdb_id', 'interface_chain_id_1', 'interface_chain_id_2', 'iid']
        write_csv(target_dir / (TASKS[task] + '.csv'), rows, columns)
    provenance = {'foldbench_revision': revision, 'ost_version': version,
                  'tamarind_ost_version_matches': version == OST_VERSION,
                  'prediction_manifest_sha256': sha256(args.predictions),
                  'reference_source': read_json(args.reference_dir / 'source.json'),
                  'ground_truth_sha256': {}, 'models': sorted({row['model'] for row in predictions})}
    # The upstream scorer formats shell commands without quoting. Safe temporary aliases support
    # original paths containing spaces and prevent command interpretation of user-supplied paths.
    with tempfile.TemporaryDirectory(prefix='proteinfold-foldbench-') as tmp:
        root = Path(tmp)
        references = root / 'references'
        references.mkdir()
        for pdb_id in sorted({row['pdb_id'] for row in predictions}):
            safe_name(pdb_id)
            reference = (args.ground_truth_dir / (pdb_id + '.cif')).resolve()
            if not reference.is_file():
                raise ValueError('Missing FoldBench reference: ' + str(reference))
            provenance['ground_truth_sha256'][pdb_id] = sha256(reference)
            (references / reference.name).symlink_to(reference)
        for model in provenance['models']:
            destination = args.output_dir / 'evaluation' / model
            destination.mkdir(parents=True)
            local = root / model
            local.mkdir()
            (local / 'raw').mkdir()
            prepared = []
            for index, row in enumerate(r for r in predictions if r['model'] == model):
                alias = local / ('prediction_{}.cif'.format(index))
                # Preserve format: .pdb inputs must still be parsed as PDB by OpenStructure.
                alias = alias.with_suffix(Path(row['prediction_path']).suffix.lower())
                if alias.suffix not in ('.pdb', '.cif', '.mmcif'):
                    raise ValueError('Unsupported prediction format: ' + str(alias.suffix))
                alias.symlink_to(row['prediction_path'])
                prepared.append(dict(row, prediction_path=str(alias)))
            prediction_csv = local / 'prediction_reference.csv'
            write_csv(prediction_csv, prepared, ['pdb_id', 'seed', 'sample', 'ranking_score', 'prediction_path'])
            command = [sys.executable, str(Path(__file__).resolve()), '_evaluate',
                       '--foldbench-dir', str(args.foldbench_dir), '--targets-dir', str(target_dir),
                       '--predictions', str(prediction_csv), '--ground-truth-dir', str(references),
                       '--output-dir', str(local), '--workers', str(args.workers)]
            with (destination / 'evaluate.log').open('w') as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
            for item in local.iterdir():
                if item.is_dir():
                    shutil.copytree(item, destination / item.name)
    write_json(args.output_dir / 'provenance.json', provenance)
    report(argparse.Namespace(evaluation_dir=args.output_dir / 'evaluation', targets_dir=target_dir,
                             reference_dir=args.reference_dir, output_dir=args.output_dir, models=provenance['models']))


def scored_value(task, row):
    if task == 'PL':
        rmsd, lddt = finite(row.get('rmsd')), finite(row.get('lddt-pli'))
        if rmsd is not None and rmsd >= 0 and lddt is not None and 0 <= lddt <= 1:
            return rmsd, rmsd < 2.0 and lddt > 0.8
    else:
        dockq = finite(row.get('dockq_score'))
        if dockq is not None and 0 <= dockq <= 1:
            return dockq, dockq >= 0.23
    return None


def select_predictions(task, targets, raw):
    grouped = defaultdict(list)
    seen = set()
    for row in raw:
        identity = (interface_key(row), row.get('model'), row.get('seed'), row.get('sample'))
        if identity in seen:
            raise ValueError('Duplicate raw evaluation row: {}'.format(identity))
        seen.add(identity)
        grouped[interface_key(row)].append(row)
    result = []
    for target in targets:
        candidates = grouped[interface_key(target)]
        valid = [row for row in candidates if scored_value(task, row) is not None]
        if any(finite(row.get('ranking_score')) is None for row in candidates):
            raise ValueError('Missing/non-finite confidence in raw results for ' + target['iid'])
        # Stable ties match pandas idxmax's first-row rule; quality metrics never break ties.
        selected = max(valid, key=lambda row: float(row['ranking_score'])) if valid else None
        original = max(candidates, key=lambda row: float(row['ranking_score'])) if candidates else None
        value = scored_value(task, selected) if selected else None
        result.append({'task': task, 'iid': target['iid'], 'pdb_id': target['pdb_id'],
                       'status': 'scored' if selected else ('unscored' if candidates else 'missing'),
                       'score': value[0] if value else None, 'success': value[1] if value else None,
                       'ranking_score': selected['ranking_score'] if selected else None,
                       'seed': selected.get('seed') if selected else None,
                       'sample': selected.get('sample') if selected else None,
                       'top_confidence_unscored': original is not None and scored_value(task, original) is None})
    return result


def summarize(rows):
    evaluated = [row for row in rows if row['status'] == 'scored']
    successes = sum(bool(row['success']) for row in evaluated)
    return {'n': len(rows), 'evaluable_n': len(evaluated), 'successes': successes,
            'rank': 100 * successes / len(evaluated) if evaluated else None,
            'rank_all': 100 * successes / len(rows) if rows else None}


def report(args):
    targets = match_targets(args.targets_dir, args.reference_dir)
    models = args.models or sorted(path.name for path in args.evaluation_dir.iterdir() if path.is_dir())
    if not models:
        raise ValueError('No local model results found')
    args.output_dir.mkdir(parents=True, exist_ok=True)
    grid, per_target = [], []
    for model in models:
        for task, stem in TASKS.items():
            path = args.evaluation_dir / model / 'raw' / (stem + '_ost.csv')
            raw = read_csv(path) if path.exists() and path.stat().st_size > 1 else []
            rows = select_predictions(task, targets[task], raw)
            per_target.extend(dict(row, model=model) for row in rows)
            grid.append(dict(summarize(rows), model=model, task=task, source='local'))
    aggregate = read_json(args.reference_dir / 'aggregate.json')
    metadata = read_json(args.reference_dir / 'models.json')
    names = {model['key']: model['displayName'] for model in metadata['models']}
    for model, tasks in aggregate['tools']['All'].items():
        for task in TASKS:
            values = tasks.get(task, {})
            grid.append(dict(model=names.get(model, model), task=task, source='Tamarind',
                             n=len(targets[task]), evaluable_n=values.get('evaluable_n'),
                             rank=values.get('rank'), rank_all=values.get('rank_all')))
    # Published AF3 values are contextual: their original target set differs from tb1's manifest.
    for task, values in aggregate.get('af3', {}).get('All', {}).items():
        if task in TASKS:
            grid.append(dict(model='AlphaFold 3 (published; original set)', task=task,
                             source='FoldBench paper', rank=values.get('rank')))
    paired = []
    reference_targets = read_json(args.reference_dir / 'per_target.json')['All']
    for model in models:
        for task in TASKS:
            local = {row['iid']: row for row in per_target
                     if row['model'] == model and row['task'] == task and row['status'] == 'scored'}
            for reference_model, records in reference_targets[task].items():
                pairs = []
                for row in records:
                    # n counts evaluable samples; rankOk=False also represents missing outputs.
                    if row['iid'] in local and (row.get('n') or 0) > 0:
                        pairs.append((bool(local[row['iid']]['success']), bool(row['rankOk'])))
                n = len(pairs)
                left, right = sum(a for a, _ in pairs), sum(b for _, b in pairs)
                paired.append({'model': model, 'reference_model': names.get(reference_model, reference_model),
                               'task': task, 'paired_n': n, 'local_successes': left,
                               'reference_successes': right,
                               'delta_percentage_points': 100 * (left - right) / n if n else None})
    write_csv(args.output_dir / 'grid.csv', grid,
              ['source', 'model', 'task', 'n', 'evaluable_n', 'successes', 'rank', 'rank_all'])
    write_csv(args.output_dir / 'per_target.csv', per_target,
              ['model', 'task', 'iid', 'pdb_id', 'status', 'score', 'success', 'ranking_score',
               'seed', 'sample', 'top_confidence_unscored'])
    write_csv(args.output_dir / 'paired.csv', paired,
              ['model', 'reference_model', 'task', 'paired_n', 'local_successes',
               'reference_successes', 'delta_percentage_points'])
    scorer_path = getattr(args, 'provenance', None)
    if scorer_path is None:
        candidate = args.evaluation_dir.parent / 'provenance.json'
        scorer_path = candidate if candidate.exists() else args.evaluation_dir / 'provenance.json'
    scorer = read_json(scorer_path) if scorer_path.exists() else None
    write_json(args.output_dir / 'report_source.json', {
        'reference': read_json(args.reference_dir / 'source.json'),
        'protocol': metadata['metrics'], 'target_counts': {task: len(rows) for task, rows in targets.items()},
        'selection': 'filter unscorable samples, then highest ranking_score per interface',
        'scorer': scorer,
    })
    render_grid(args.output_dir, grid, metadata)


def render_grid(output_dir, grid, metadata):
    tables = []
    for metric, title in [('rank', 'Evaluable interfaces'), ('rank_all', 'All interfaces')]:
        rows = []
        grouped = defaultdict(dict)
        for row in grid:
            grouped[(row['source'], row['model'])][row['task']] = row
        for (source, model), tasks in grouped.items():
            cells = []
            for task in TASKS:
                row = tasks.get(task, {})
                value = row.get(metric)
                display = '{:.2f}%'.format(value) if value is not None else '—'
                count = row.get('evaluable_n') if metric == 'rank' else row.get('n')
                note = 'n={}'.format(count) if count is not None else 'n unavailable'
                cells.append('<td>{}<small>{}</small></td>'.format(display, note))
            rows.append('<tr><th>{}<small>{}</small></th>{}</tr>'.format(
                html.escape(model), html.escape(source), ''.join(cells)))
        tables.append('<section id="{}" {}><h2>{}</h2><table><thead><tr><th>Model</th>{}</tr></thead>'
                      '<tbody>{}</tbody></table></section>'.format(
                          metric, 'hidden' if metric == 'rank_all' else '', title,
                          ''.join('<th>{}</th>'.format(task) for task in TASKS), ''.join(rows)))
    # Use provenance selected for these inputs, never stale output from an older report.
    source_path = output_dir / 'report_source.json'
    source = read_json(source_path) if source_path.exists() else {}
    scorer = source.get('scorer')
    version_note = ('OpenStructure: {}. '.format(scorer['ost_version']) if scorer else
                    'Imported scores: evaluator version not verified. ')
    if scorer and scorer.get('tamarind_ost_version_matches'):
        version_note += 'Scorer version matches Tamarind tb1. '
    if scorer and not scorer.get('tamarind_ost_version_matches', True):
        version_note += 'SMOKE TEST: scorer version differs from Tamarind; scores are not protocol-matched. '
    document = '''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width"><title>FoldBench comparison</title>
<style>body{font:16px system-ui;margin:2rem auto;max-width:1100px;padding:0 1rem;color:#17263c}
table{border-collapse:collapse;width:100%}td,th{padding:.8rem;text-align:right;border-bottom:1px solid #dbe2ea}
th:first-child{text-align:left}small{display:block;font-weight:400;color:#586779;font-size:.75rem}
select,input{padding:.5rem;margin:.5rem}p{line-height:1.5}section[hidden]{display:none}</style>
<h1>FoldBench comparison</h1><p>Existing predictions scored per interface. PP and AbAg: DockQ ≥ 0.23.
PL: ligand RMSD &lt; 2 Å and lDDT-PLI &gt; 0.8. Highest confidence among evaluable samples,
following FoldBench's filter-then-rank order.</p><p>SCORER_NOTE</p>
<label>Denominator <select id="denominator"><option value="rank">Evaluable interfaces</option>
<option value="rank_all">All interfaces (missing/unscored count as failures)</option></select></label>
<label>Filter models <input id="filter" type="search" placeholder="Model name"></label>
TABLES
<p>Each cell shows success rate and denominator. Different evaluable sets can change model ordering.
<a href="paired.csv">Paired comparisons</a> use only interfaces evaluated by both runs.
<a href="per_target.csv">Per-interface results</a> retain missing and unscored outcomes.</p>
<details><summary>Reference protocol and provenance</summary><p>PROTOCOL</p>
<p>Published AlphaFold 3 results use the original FoldBench target set and are shown for context.</p>
<a href="report_source.json">Downloaded reference metadata</a> · <a href="grid.csv">Grid CSV</a> ·
<a href="https://app.tamarind.bio/benchmarks?b=tb1">Tamarind tb1</a></details>
<script>document.getElementById('denominator').onchange=e=>{for(const s of document.querySelectorAll('section'))s.hidden=s.id!==e.target.value};
document.getElementById('filter').oninput=e=>{for(const r of document.querySelectorAll('tbody tr'))r.hidden=!r.textContent.toLowerCase().includes(e.target.value.toLowerCase())};</script></html>'''
    document = document.replace('SCORER_NOTE', html.escape(version_note)).replace('TABLES', ''.join(tables))
    document = document.replace('PROTOCOL', html.escape(metadata['metrics']['comparability']))
    (output_dir / 'grid.html').write_text(document)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest='command', required=True)
    fetch = subparsers.add_parser('fetch-reference', help='Save the current public tb1 export and content hashes')
    fetch.add_argument('--output-dir', required=True, type=Path)
    for name in ('score', 'report', '_evaluate'):
        command = subparsers.add_parser(name)
        command.add_argument('--targets-dir', required=True, type=Path)
        command.add_argument('--output-dir', required=True, type=Path)
        if name != '_evaluate':
            command.add_argument('--reference-dir', required=True, type=Path)
        if name != 'report':
            command.add_argument('--foldbench-dir', required=True, type=Path)
            command.add_argument('--ground-truth-dir', required=True, type=Path)
            command.add_argument('--predictions', required=True, type=Path)
            command.add_argument('--workers', type=int, default=2)
        if name == 'score':
            command.add_argument('--allow-version-mismatch', action='store_true')
        if name == 'report':
            command.add_argument('--evaluation-dir', required=True, type=Path)
            command.add_argument('--provenance', type=Path,
                                 help='Scoring provenance.json when regenerating reports')
            command.add_argument('--models', nargs='+')
    args = parser.parse_args(argv)
    if sys.version_info < MIN_PYTHON:
        parser.error('Python 3.10 or newer is required')
    for key, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, key, value.resolve())
    if hasattr(args, 'workers') and args.workers < 1:
        parser.error('--workers must be positive')
    try:
        {'fetch-reference': fetch_reference, 'score': score, 'report': report, '_evaluate': evaluate_official}[args.command](args)
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, '{}\n'.format(error))


if __name__ == '__main__':
    main()
