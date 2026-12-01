"""Unit tests for FoldBench report logic; no FoldBench/OpenStructure install required."""
import csv
import importlib.util
import json
import tempfile
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch

SCRIPT = Path(__file__).resolve().parents[1] / 'bin' / 'foldbench_compare.py'
SPEC = importlib.util.spec_from_file_location('foldbench_compare', str(SCRIPT))
fb = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(fb)


def interface(pdb='1abc-assembly1', chain1='A', chain2='B'):
    return {'pdb_id': pdb, 'interface_chain_id_1': chain1, 'interface_chain_id_2': chain2}


class FoldBenchCompareTest(unittest.TestCase):
    def test_evaluator_scores_each_prediction_once_and_extracts_all_interfaces(self):
        import pandas as pd
        from argparse import Namespace
        from unittest.mock import Mock

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'raw').mkdir()
            prediction = dict(pdb_id='1abc-assembly1', seed='001', sample='01',
                              ranking_score='0.9', prediction_path='/model.cif')
            fb.write_csv(root / 'predictions.csv', [prediction], list(prediction))
            for task, stem in fb.TASKS.items():
                rows = [interface(), interface(chain2='C')] if task == 'PP' else []
                fb.write_csv(root / (stem + '.csv'), rows, list(interface()))
            evaluate = Mock()
            extract = Mock(side_effect=lambda args: dict(args[0], dockq_score=.8))
            package = types.ModuleType('evaluation')
            package.eval_by_ost = evaluate
            module = types.ModuleType('evaluation.eval_by_ost')
            module.ost_get_result = extract
            original_path = list(sys.path)
            try:
                with patch.dict(sys.modules, {'evaluation': package, 'evaluation.eval_by_ost': module}):
                    fb.evaluate_official(Namespace(foldbench_dir=root, predictions=root / 'predictions.csv',
                                                  targets_dir=root, output_dir=root,
                                                  ground_truth_dir=root, workers=2))
            finally:
                sys.path[:] = original_path
            evaluate.assert_called_once()
            submitted = evaluate.call_args.args[0]
            self.assertEqual(len(submitted), 1)
            self.assertEqual(submitted.iloc[0]['seed'], '001')
            self.assertEqual(extract.call_count, 2)
            result = pd.read_csv(root / 'raw' / 'interface_protein_protein_ost.csv', dtype=str)
            self.assertEqual(list(result.interface_chain_id_2), ['B', 'C'])

    def test_filter_unscorable_before_ranking(self):
        target = dict(interface(), iid='target-1')
        raw = [dict(interface(), model='m', seed='0', sample='0', ranking_score='0.99',
                     dockq_score='nan'),
               dict(interface(), model='m', seed='1', sample='1', ranking_score='0.50',
                    dockq_score='0.23')]
        result = fb.select_predictions('PP', [target], raw)[0]
        self.assertEqual(result['status'], 'scored')
        self.assertEqual(result['seed'], '1')
        self.assertTrue(result['success'])
        self.assertTrue(result['top_confidence_unscored'])

    def test_duplicate_raw_rows_rejected(self):
        row = dict(interface(), model='m', seed='0', sample='0', ranking_score='0.5', dockq_score='0.3')
        with self.assertRaisesRegex(ValueError, 'Duplicate raw evaluation row'):
            fb.select_predictions('PP', [dict(interface(), iid='x')], [row, dict(row)])

    def test_empty_task_targets_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            targets, refs = root / 'targets', root / 'refs'
            targets.mkdir(); refs.mkdir()
            for stem in fb.TASKS.values():
                with (targets / (stem + '.csv')).open('w') as handle:
                    handle.write('pdb_id,interface_chain_id_1,interface_chain_id_2\n')
            (refs / 'targets.json').write_text(json.dumps({'targets': []}))
            matched = fb.match_targets(targets, refs)
            self.assertEqual([len(value) for value in matched.values()], [0, 0, 0])

    def test_two_board_ids_cannot_alias_same_interface(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            targets, refs = root / 'targets', root / 'refs'
            targets.mkdir(); refs.mkdir()
            row = interface()
            for task, stem in fb.TASKS.items():
                with (targets / (stem + '.csv')).open('w', newline='') as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(row))
                    writer.writeheader()
                    if task == 'PP':
                        writer.writerow(row)
            entry = {'iid': 'first', 'task': 'PP', 'pdbId': '1ABC', 'chains': ['A', 'B']}
            (refs / 'targets.json').write_text(json.dumps({'targets': [entry, dict(entry, iid='second')]}))
            with self.assertRaisesRegex(ValueError, 'Multiple board interfaces map'):
                fb.match_targets(targets, refs)

    def test_report_regeneration_keeps_mismatched_scorer_banner(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            targets, refs, evaluation, output = [root / name for name in ('targets', 'refs', 'eval', 'out')]
            for path in (targets, refs, evaluation / 'm' / 'raw'):
                path.mkdir(parents=True)
            for stem in fb.TASKS.values():
                with (targets / (stem + '.csv')).open('w') as handle:
                    handle.write('pdb_id,interface_chain_id_1,interface_chain_id_2\n')
            (refs / 'targets.json').write_text(json.dumps({'targets': []}))
            (refs / 'aggregate.json').write_text(json.dumps({'tools': {'All': {}}, 'af3': {'All': {}}}))
            (refs / 'models.json').write_text(json.dumps({'models': [], 'metrics': {'comparability': 'protocol'}}))
            (refs / 'per_target.json').write_text(json.dumps({'All': {task: {} for task in fb.TASKS}}))
            (refs / 'source.json').write_text('{}')
            scorer = {'ost_version': '2.12.0', 'tamarind_ost_version_matches': False}
            (root / 'provenance.json').write_text(json.dumps(scorer))
            args = type('Args', (), {'targets_dir': targets, 'reference_dir': refs,
                                     'evaluation_dir': evaluation, 'output_dir': output, 'models': ['m']})
            fb.report(args)
            self.assertIn('SMOKE TEST', (output / 'grid.html').read_text())
            self.assertEqual(json.loads((output / 'report_source.json').read_text())['scorer'], scorer)
            # Reusing an output directory must not resurrect its old provenance.
            (output / 'provenance.json').write_text(json.dumps({'ost_version': '2.11.1',
                                                             'tamarind_ost_version_matches': True}))
            fb.report(args)
            self.assertIn('SMOKE TEST', (output / 'grid.html').read_text())

    def test_thresholds_and_invalid_scores(self):
        self.assertEqual(fb.scored_value('PP', {'dockq_score': '0.23'}), (0.23, True))
        self.assertEqual(fb.scored_value('PP', {'dockq_score': '0.229'}), (0.229, False))
        for rmsd, lddt, success in [('2', '.9', False), ('1', '.8', False), ('1', '.81', True)]:
            self.assertEqual(fb.scored_value('PL', {'rmsd': rmsd, 'lddt-pli': lddt})[1], success)
        for invalid in ['nan', 'inf', '-1', '1.1']:
            self.assertIsNone(fb.scored_value('PP', {'dockq_score': invalid}))

    def test_missing_and_unscored_denominators(self):
        targets = [dict(interface(pdb='p' + str(i)), iid=str(i)) for i in range(3)]
        raw = [dict(targets[0], seed='0', sample='0', ranking_score='1', dockq_score='.5'),
               dict(targets[1], seed='0', sample='0', ranking_score='1', dockq_score='nan')]
        rows = fb.select_predictions('PP', targets, raw)
        self.assertEqual([row['status'] for row in rows], ['scored', 'unscored', 'missing'])
        summary = fb.summarize(rows)
        self.assertEqual(summary['rank'], 100)
        self.assertAlmostEqual(summary['rank_all'], 100 / 3)
        self.assertEqual(summary['evaluable_n'], 1)


if __name__ == '__main__':
    unittest.main()
