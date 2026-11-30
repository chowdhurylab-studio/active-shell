"""Regression tests for the in-repository PocketMatch v2 Step3 scorer."""

from __future__ import annotations

from pathlib import Path
import struct
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pocketmatch.cli import main  # noqa: E402
from pocketmatch.core import (  # noqa: E402
    CabbageFormatError,
    format_pairs,
    format_scores,
    read_cabbage,
    score_all,
)

SAMPLES = ROOT / "tests" / "data" / "pocketmatch"
DESCRIPTORS = ROOT / "data" / "examples" / "pocketmatch_descriptors" / "5A"
END_MARKER = b"END-FILE" + struct.pack("<ii", 2_147_483_647, 2_147_483_647)
EXAMPLE_PAIR = (
    DESCRIPTORS / "pocket_1A3H_A.pdb.cabbage",
    DESCRIPTORS / "pocket_1G01_A.pdb.cabbage",
)


def combine(descriptors: tuple[Path, ...], destination: Path) -> Path:
    """Concatenate complete descriptor units behind one END-FILE sentinel."""
    units = []
    for path in descriptors:
        data = path.read_bytes()
        if not data.endswith(END_MARKER):
            raise AssertionError(f"{path} lacks the PocketMatch sentinel")
        units.append(data[: -len(END_MARKER)])
    destination.write_bytes(b"".join(units) + END_MARKER)
    return destination


class NativeRegressionTests(unittest.TestCase):
    def test_matches_native_step3_output(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            combined = combine(EXAMPLE_PAIR, Path(directory) / "pair.cabbage")
            pockets = read_cabbage(combined)
            records = score_all(pockets)

        self.assertEqual([pocket.name.rstrip("_") for pocket in pockets],
                         ["pocket_1A3H_A.pdb", "pocket_1G01_A.pdb"])
        self.assertEqual(format_scores(records).encode("ascii"),
                         (SAMPLES / "expected_score.txt").read_bytes())
        self.assertEqual(format_pairs(records),
                         (SAMPLES / "expected_pairs.txt").read_bytes())

    def test_each_example_descriptor_has_one_unit(self) -> None:
        for path in sorted(DESCRIPTORS.glob("*.cabbage")):
            with self.subTest(path=path.name):
                self.assertEqual(len(read_cabbage(path)), 1)

    def test_cli_refuses_overwrite_then_writes_with_force(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            combined = combine(EXAMPLE_PAIR, directory / "pair.cabbage")
            scores = directory / "scores.txt"
            pairs = directory / "pairs.txt"
            scores.write_text("existing", encoding="ascii")
            self.assertEqual(
                main([str(combined), "--scores", str(scores), "--pairs", str(pairs)]),
                2,
            )
            self.assertEqual(
                main([
                    str(combined), "--scores", str(scores), "--pairs", str(pairs),
                    "--force",
                ]),
                0,
            )
            self.assertEqual(scores.read_bytes(),
                             (SAMPLES / "expected_score.txt").read_bytes())
            self.assertEqual(pairs.read_bytes(),
                             (SAMPLES / "expected_pairs.txt").read_bytes())

    def test_rejects_missing_sentinel(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            invalid = Path(directory) / "invalid.cabbage"
            invalid.write_bytes(EXAMPLE_PAIR[0].read_bytes()[:-1])
            with self.assertRaisesRegex(CabbageFormatError, "sentinel"):
                read_cabbage(invalid)

    def test_cli_does_not_write_one_output_when_the_other_exists(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            combined = combine(EXAMPLE_PAIR, directory / "pair.cabbage")
            scores = directory / "scores.txt"
            pairs = directory / "pairs.txt"
            pairs.write_bytes(b"existing")
            self.assertEqual(
                main([str(combined), "--scores", str(scores), "--pairs", str(pairs)]),
                2,
            )
            self.assertFalse(scores.exists())


if __name__ == "__main__":
    unittest.main()
