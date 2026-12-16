"""Offline tests. No proprietary binaries or user data required."""
import argparse
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("local_adapter", ROOT / "scripts/ligplus.py")
lp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lp)


class LigPlusTests(unittest.TestCase):
    def test_installed_entrypoints(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            subprocess.run([sys.executable, str(ROOT / "scripts/install_skills.py"), "--target", tmp,
                            "--skills", "zy-ai4bio", "gnina-dock", "diffdock"], check=True, capture_output=True)
            for skill, script in (("zy-ai4bio", "ligplus.py"), ("gnina-dock", "run_gnina_pipeline.py"),
                                  ("diffdock", "analyze_interactions.py")):
                shared = target / skill / "scripts/ligplus.py"
                self.assertEqual(shared.read_bytes(), (ROOT / "scripts/ligplus.py").read_bytes())
                self.assertTrue((target / skill / "references/ligplus.md").is_file())
                p = subprocess.run([sys.executable, str(shared.with_name(script)), "--help"],
                                   cwd=tmp, capture_output=True, check=True)
                self.assertIn(b"--ligplus-home", p.stdout)

    def test_off_auto_required_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            args = argparse.Namespace(ligplus_home=out / "absent", ligplus="off", ligand_code="LIG")
            self.assertEqual(lp.render(args, None, None, out)["status"], "disabled")
            self.assertEqual(list(out.iterdir()), [])
            args.ligplus = "auto"
            self.assertEqual(lp.render(args, None, None, out)["status"], "unavailable")
            existing = out / "ligplus_pose1/manifest.json"
            before = existing.read_bytes()
            args.ligplus = "required"
            with self.assertRaises(RuntimeError):
                lp.render(args, None, None, out)
            self.assertEqual(existing.read_bytes(), before)

    def test_bond_mismatch_stops_publication(self):
        good = "Bond   1. Atoms 1001 [ C1  LIG  501  L] -> 1002 [ O1  LIG  501  L]ce  1.2800 d CONECT"
        lp.validate_bonds(good, {(1001, 1002): "DOUB"}, "LIG")
        for wrong in (good.replace(" d ", " - "), good.replace("1002", "1001"), good+"\n"+good, ""):
            with self.assertRaises(ValueError):
                lp.validate_bonds(wrong, {(1001, 1002): "DOUB"}, "LIG")

    def test_contact_direction(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            header = "title\n\ncolumns\n"
            (d / "ligplot.hhb").write_text(header + "TYR A  473   OH      LIG L  501   O1     2.97\n"
                "LIG L  501   N1      ASP B  123   OD2    3.10\n")
            (d / "ligplot.nnb").write_text(header + "LIG L  501   C4      PHE A  363   CE2    3.70\n")
            rows = lp.contacts(d, "LIG")
            self.assertEqual([r["donor"] for r in rows], ["protein", "ligand", ""])
            self.assertEqual([r["residue"] for r in rows], ["TYR473", "ASP123", "PHE363"])
            self.assertEqual(rows[1]["protein_atom"], "OD2")

    @unittest.skipUnless(importlib.util.find_spec("rdkit"), "RDKit optional")
    def test_meeko_pose_selection_and_fixed_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            rec = d / "protein.pdb"
            rec.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n")
            ligand = d / "poses.pdbqt"
            ligand.write_text("".join(
                f"MODEL {idx}\nREMARK SMILES CO\nREMARK SMILES IDX 1 2 2 1\n"
                f"ATOM      1  O   UNL     1       {i}.000   0.000   1.400\n"
                f"ATOM      2  C   UNL     1       {i}.000   0.000   0.000\nENDMDL\n"
                for idx, i in ((1, 3), (2, 2))))
            expected, info = lp.make_input(d, rec, ligand, 2)
            self.assertEqual(info["nearest_A"], 2.0)
            self.assertEqual(len(expected), 1)
            self.assertTrue(all(len(line) == 80 for line in (d / "complex.pdb").read_text().splitlines()))
            with self.assertRaises(ValueError):
                lp.ligand_mol(ligand, 3)


if __name__ == "__main__":
    unittest.main()
