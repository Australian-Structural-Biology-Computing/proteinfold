"""Tests for the OpenStructure benchmark wrapper.

Run inside the BENCHMARK_STRUCTURE container so the ``ost`` Python bindings and
``compare-structures`` command are both available.
"""

import json
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "benchmark_structure.py"
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "benchmark"


def structure(chains):
    lines = []
    for chain in chains:
        for residue in range(1, 13):
            x = residue * 3.8
            for name, dx, y, z, element in [
                ("N", 0.0, 0.0, 0.0, "N"),
                ("CA", 1.3, 0.7, 0.0, "C"),
                ("C", 2.5, 0.0, 0.0, "C"),
                ("O", 2.8, -1.2, 0.0, "O"),
                ("CB", 1.3, 0.7, 1.5, "C"),
            ]:
                lines.append(
                    f"ATOM  {len(lines) + 1:5d} {name:4s} ALA {chain}{residue:4d}    "
                    f"{x + dx:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2s}  \n"
                )
    return "".join(lines) + "END\n"


class BenchmarkStructureTest(unittest.TestCase):
    def run_fixture_comparison(self, model):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "scores.json"
            process = subprocess.run(
                [
                    "python3",
                    str(SCRIPT),
                    "--model",
                    str(model),
                    "--reference",
                    str(FIXTURES / "reference.pdb"),
                    "--output",
                    str(output),
                ],
                capture_output=True,
                text=True,
            )
            result = json.loads(output.read_text()) if output.exists() else None
            return process, result

    def run_comparison(self, model_chains, reference_chains):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            model = root / "model.pdb"
            reference = root / "reference.pdb"
            output = root / "scores.json"
            model.write_text(structure(model_chains))
            reference.write_text(structure(reference_chains))
            process = subprocess.run(
                ["python3", str(SCRIPT), "--model", str(model), "--reference", str(reference), "--output", str(output)],
                capture_output=True,
                text=True,
            )
            result = json.loads(output.read_text()) if output.exists() else None
            return process, result

    def test_reports_multiple_chains_as_unsupported(self):
        process, result = self.run_comparison("AB", "A")
        self.assertEqual(process.returncode, 0, process.stderr)
        self.assertEqual(result['execution_status'], 'success')
        self.assertEqual(result['evaluation_status'], 'unsupported')
        self.assertIsNone(result['tm_score'])

    def test_real_comparison_scores_identical_and_deformed_models(self):
        identical_process, identical = self.run_fixture_comparison(FIXTURES / "reference.pdb")
        self.assertEqual(identical_process.returncode, 0, identical_process.stderr)
        self.assertEqual(identical["status"], "SUCCESS")
        self.assertEqual(identical["lddt"], 1.0)
        self.assertEqual(identical["tm_score"], 1.0)
        self.assertEqual(identical['evaluation_status'], 'scored')
        self.assertEqual(identical['reference_coverage'], 1.0)
        self.assertEqual(identical['scored_residues'], 20)
        self.assertEqual(identical["chain_mapping"], identical["usalign_mapping"])

        deformed_process, deformed = self.run_fixture_comparison(FIXTURES / "model_deformed.pdb")
        self.assertEqual(deformed_process.returncode, 0, deformed_process.stderr)
        self.assertEqual(deformed["status"], "SUCCESS")
        self.assertAlmostEqual(deformed["lddt"], 0.645, places=3)
        self.assertAlmostEqual(deformed["tm_score"], 0.505, places=3)
        self.assertLess(deformed["lddt"], identical["lddt"])
        self.assertLess(deformed["tm_score"], identical["tm_score"])
        self.assertEqual(deformed["chain_mapping"], deformed["usalign_mapping"])

    def test_score_validation(self):
        spec = importlib.util.spec_from_file_location("benchmark_structure", SCRIPT)
        benchmark = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(benchmark)
        data = {
            "status": "SUCCESS", "model_chains": ["A"], "reference_chains": ["B"],
            "chain_mapping": {"B": "A"}, "usalign_mapping": {"B": "A"}, "lddt": 1.0, "tm_score": 0.8,
        }
        original_compare = benchmark.compare

        def compare(model, reference, output, scores=False):
            return data if scores else original_compare(model, reference, output)

        with patch.object(benchmark, 'compare', side_effect=compare):
            for invalid in (None, True, float('nan'), float('inf'), -0.1, 1.1):
                data['tm_score'] = invalid
                result = benchmark.evaluate(FIXTURES / 'reference.pdb', FIXTURES / 'reference.pdb')
                self.assertEqual(result['evaluation_status'], 'unreliable_prediction')
                self.assertIn('invalid tm_score', result['failure_reason'])
                self.assertIsNone(result['lddt'])

    def test_mmcif_input_preserves_scores_and_mask(self):
        from ost import io

        with tempfile.TemporaryDirectory() as tmp:
            model = Path(tmp) / 'model.mmcif'
            # PDB input lacks mmCIF entity/chain annotations; let the writer
            # infer them rather than requiring an already conforming entity.
            io.SaveMMCIF(io.LoadPDB(str(FIXTURES / 'reference.pdb')), str(model), mmcif_conform=False)
            process, result = self.run_fixture_comparison(model)
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertEqual(result['evaluation_status'], 'scored', result.get('failure_reason'))
            self.assertEqual(result['scored_residues'], 20)
            self.assertEqual(result['lddt'], 1.0)
            self.assertEqual(result['tm_score'], 1.0)

    def test_missing_input_reports_evaluation_failure_without_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            process, result = self.run_fixture_comparison(Path(tmp) / 'absent.pdb')
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertEqual(result['evaluation_status'], 'evaluation_failure')
            self.assertTrue(result['failure_reason'])
            self.assertIsNone(result['lddt'])
            self.assertIsNone(result['tm_score'])

    def test_malformed_mmcif_reports_unreliable_prediction_without_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            malformed = root / 'malformed.cif'
            for contents in ('invalid structure', 'data_test\nloop_\n_atom_site.group_PDB\nATOM\n'):
                malformed.write_text(contents)
                for side in ('model', 'reference'):
                    with self.subTest(contents=contents, side=side):
                        inputs = dict.fromkeys(('model', 'reference'), FIXTURES / 'reference.pdb')
                        inputs[side] = malformed
                        output = root / 'scores.json'
                        output.unlink(missing_ok=True)
                        process = subprocess.run(
                            [sys.executable, str(SCRIPT), '--model', str(inputs['model']),
                             '--reference', str(inputs['reference']), '--output', str(output)],
                            capture_output=True, text=True,
                        )
                        self.assertEqual(process.returncode, 0, process.stderr)
                        result = json.loads(output.read_text())
                        self.assertEqual(result['execution_status'], 'success')
                        self.assertEqual(result['evaluation_status'], 'unreliable_prediction')
                        self.assertIn('Could not parse structure', result['failure_reason'])
                        self.assertIsNone(result['lddt'])
                        self.assertIsNone(result['tm_score'])

    def test_missing_residues_are_masked_in_either_direction(self):
        with tempfile.TemporaryDirectory() as tmp:
            truncated = Path(tmp) / 'truncated.pdb'
            truncated.write_text(''.join(
                line for line in (FIXTURES / 'reference.pdb').read_text().splitlines(True)
                if not line.startswith(('ATOM', 'HETATM')) or int(line[22:26]) not in (8, 9, 10)
            ))
            for model, reference, expected_ref, expected_model in [
                (truncated, FIXTURES / 'reference.pdb', 0.85, 1.0),
                (FIXTURES / 'reference.pdb', truncated, 1.0, 0.85),
            ]:
                output = Path(tmp) / 'score.json'
                subprocess.run([sys.executable, str(SCRIPT), '--model', str(model),
                                '--reference', str(reference), '--output', str(output)], check=True)
                result = json.loads(output.read_text())
                self.assertEqual(result['evaluation_status'], 'scored', result.get('failure_reason'))
                self.assertEqual(result['scored_residues'], 17)
                self.assertEqual(result['reference_coverage'], expected_ref)
                self.assertEqual(result['model_coverage'], expected_model)
                self.assertEqual(result['tm_score'], 1.0)
                self.assertEqual(result['lddt'], 1.0)
                excluded = result['residue_mask']['excluded_reference_residues' if expected_ref < 1 else 'excluded_model_residues']
                self.assertEqual(excluded, ['A.10.', 'A.8.', 'A.9.'])


if __name__ == "__main__":
    unittest.main()
