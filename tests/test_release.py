"""Offline checks for release inputs. No GitHub access needed."""
import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("release_builder", ROOT / "scripts/build_release.py")
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


class ReleaseTests(unittest.TestCase):
    def test_semantic_version_only_in_frontmatter(self):
        self.assertEqual(release.version("---\nversion: 1.2.10\n---\nversion: 2.0.0"), "v1.2.10")
        for field in ("1.2", "01.2.3", "1.2.3\nversion: 2.0.0", "1.2.3; echo invalid"):
            with self.assertRaises(ValueError):
                release.version("---\nversion: " + field + "\n---")

    def test_release_body_uses_commit_pinned_images(self):
        with patch.object(release, "git") as git:
            _, body = release.release_text(
                "# Build v1.0.0｜版本\n\n![demo](../figures/01-example.png)", "v1.0.0", "abc")
            self.assertIn("/abc/docs/figures/01-example.png", body)
            git.assert_called_once_with("cat-file", "-e", "abc:docs/figures/01-example.png")

    def test_missing_or_wrong_release_notes(self):
        for text in ("# Build v1.0.0", "# Build v1.0.01\nDetails", "New release\nDetails"):
            with self.assertRaises(ValueError):
                release.release_text(text, "v1.0.0", "abc")
