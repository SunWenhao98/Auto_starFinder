"""相同样本但不同变换的复核输出必须能被识别。"""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from heflow.adapter import write_rows
from heflow.sources import summary_inputs


class CrossBatch(unittest.TestCase):
    def test_distinct_fit(self):
        with TemporaryDirectory() as t:
            base = Path(t)
            sample = dict(sample_id="A", scan="r", reference_round="round005")
            for name in ("case", "other", "review"):
                folder = base/name/"inputs"
                folder.mkdir(parents=True)
                reg = str(base/"case/adjusted/x") if name == "review" else "adjusted/x"
                write_rows(folder/"sample.csv", [sample])
                write_rows(folder/"atlas.csv", [dict(**sample,reg=reg)])
            link = dict(sample_id="A", evidence_dir=base/"case", result_dir=base/"review")
            case, _, reg = summary_inputs("A", None, [link])
            self.assertEqual(case, base/"review")
            self.assertEqual(reg, base/"case/adjusted/x")
            link["evidence_dir"] = base/"other"
            with self.assertRaises(ValueError):
                summary_inputs("A", None, [link])
