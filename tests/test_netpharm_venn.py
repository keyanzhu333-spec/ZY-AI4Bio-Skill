"""Check the schematic geometry without writing any image files."""
from importlib.util import find_spec
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch


@unittest.skipUnless(find_spec("matplotlib"), "requires plotting dependencies")
class VennTests(unittest.TestCase):
    def test_fixed_circles_and_union_labels(self):
        scripts = Path(__file__).resolve().parents[1] / "skills/netpharm-analysis/scripts"
        with patch.object(sys, "path", [str(scripts), *sys.path]):
            from gallery import targets, theme

        ctx = SimpleNamespace(drug="Drug", short="D", disease="Disease", brand="Demo", cfg={})
        self.addCleanup(theme.active.reset, theme.active.set(ctx))
        for disease, drug, common in [(1661, 174, 73), (5000, 10, 0), (10, 10, 10),
                                      (5, 20, 5), (0, 10, 0)]:
            with self.subTest(counts=(disease, drug, common)), patch.object(targets, "finish") as finish:
                ctx.counts = dict(disease=disease, drug=drug, common=common)
                targets.venn(ctx)
                fig, _, note = finish.call_args.args
                self.addCleanup(theme.plt.close, fig)
                ax = fig.axes[0]
                left, right = [p for p in ax.patches if not p.get_fill()]
                self.assertEqual(left.radius, right.radius)
                self.assertEqual(left.center, (-right.center[0], right.center[1]))
                self.assertTrue(0 < right.center[0] < right.radius)
                union = disease + drug - common
                self.assertIn(f"union of {union:,} genes", note)
                for x, count in [(-left.radius, disease-common), (0, common), (right.radius, drug-common)]:
                    labels = [t.get_text() for t in ax.texts if t.get_position()[0] == x]
                    self.assertIn(f"{count:,}", labels)
                    self.assertIn(targets._pct(count, union), labels)
