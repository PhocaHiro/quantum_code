"""Sampling and whole-circuit aggregation checks for the fresh paper protocol."""
import unittest
import hashlib
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

from paper_ecadd import aggregate_shards, load_configuration, seed_for


class PaperProtocolTest(unittest.TestCase):
    def test_archived_sources_preserve_results_but_cannot_authorize_new_shots(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            original = "original verifier\n"
            sha = hashlib.sha256(original.encode()).hexdigest()
            (root / "engine.py").write_text("modified verifier\n")
            (root / "configuration.json").write_text(json.dumps(dict(source_sha256={"engine.py": sha})))
            archive = dict(sources={"engine.py": dict(sha256=sha, utf8_source=original)})
            archive_path = root / "execution_sources.json"
            archive_path.write_text(json.dumps(archive))
            with patch("paper_ecadd.HERE", root):
                self.assertEqual(load_configuration(root)[0]["source_sha256"]["engine.py"], sha)
                with self.assertRaisesRegex(ValueError, "Cannot execute additional shots"):
                    load_configuration(root, require_current_sources=True)
                archive["sources"]["engine.py"]["utf8_source"] = "corrupted archive"
                archive_path.write_text(json.dumps(archive))
                with self.assertRaisesRegex(ValueError, "archive mismatch"):
                    load_configuration(root)

    def test_unchanged_sources_can_execute_without_an_archive(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "engine.py"
            source.write_text("current verifier\n")
            sha = hashlib.sha256(source.read_bytes()).hexdigest()
            (root / "configuration.json").write_text(json.dumps(dict(source_sha256={"engine.py": sha})))
            with patch("paper_ecadd.HERE", root):
                load_configuration(root, require_current_sources=True)
                source.unlink()
                with self.assertRaisesRegex(ValueError, "Missing recorded execution source"):
                    load_configuration(root)

    def test_partial_data_cannot_certify_and_edges_are_not_binomial_samples(self):
        c = dict(random_shots=102400, forced_edge_shots=5,
                 family_delta=2.0**-128, per_circuit_delta=2.0**-128/6,
                 target_failure_rate=.001)
        shard = dict(result=dict(counts=dict(fail=1, bit_fail=1, phase_fail=1, scratch_fail=0),
            groups=dict(uniform_window=dict(shots=51200, fail=1, bit_fail=1, phase_fail=1, scratch_fail=0),
                        doubling=dict(shots=5, fail=0)), simulation_seconds=1, operations=dict(CCX=7)))
        r = aggregate_shards(c, [shard])
        self.assertEqual(r["failures"], 1)  # Bit and phase failure are the same trajectory.
        self.assertEqual(r["random_shots"], 51200)
        self.assertEqual(r["edge_shots"], 5)
        self.assertFalse(r["passes"])
        second = dict(result=dict(counts=dict(fail=0),
            groups=dict(uniform_window=dict(shots=51200, fail=0)),
            simulation_seconds=1, operations=dict(CCX=7)))
        r = aggregate_shards(c, [shard, second])
        self.assertTrue(r["passes"])
        self.assertGreater(r["upper_family"], r["upper_delta_2_neg_128"])

    def test_measurement_inputs_and_shards_have_separate_reproducible_seeds(self):
        c = dict(sampling_nonce="ab"*32)
        sha = "cd"*32
        first = seed_for(c, sha, 0, "inputs")
        self.assertEqual(first, seed_for(c, sha, 0, "inputs"))
        self.assertNotEqual(first, seed_for(c, sha, 1, "inputs"))
        self.assertNotEqual(first, seed_for(c, sha, 0, "measurements"))


if __name__ == "__main__":
    unittest.main()
