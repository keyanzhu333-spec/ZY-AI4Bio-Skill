"""Build and smoke-test the complete skill bundle from a committed Git tree."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ROUTER = "zy-ai4bio/SKILL.md"
REPO = "keyanzhu333-spec/ZY-AI4Bio-Skill"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode("utf-8").strip()


def version(text):
    parts = text.split("---", 2)
    if len(parts) != 3 or parts[0].strip():
        raise ValueError("Missing skill frontmatter")
    fields = re.findall(r"^version:[ \t]*(\S+)[ \t]*$", parts[1], re.M)
    if len(fields) != 1 or not re.fullmatch(r"(?:0|[1-9]\d*)(?:\.(?:0|[1-9]\d*)){2}", fields[0], re.ASCII):
        raise ValueError("Expected one version: X.Y.Z in " + ROUTER)
    return "v" + fields[0]


def release_text(text, tag, commit):
    title, _, body = text.strip().partition("\n")
    if not title.startswith("# ") or tag not in title.split("｜")[0].split() or not body.strip():
        raise ValueError("Release notes require a title with the exact tag and a nonempty body")
    def image(match):
        filename = match[1]
        path = f"docs/figures/{filename}"
        git("cat-file", "-e", f"{commit}:{path}")
        return f"](https://raw.githubusercontent.com/{REPO}/{commit}/{path})"
    body = re.sub(r"\]\(\.\./figures/([a-zA-Z0-9_-]+\.png)\)", image, body)
    if "](../" in body or "](./" in body:
        raise ValueError("Use absolute URLs for non-gallery links in release notes")
    return title[2:].strip(), body.strip() + "\n"


def check_bundle(path, prefix):
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path) as z:
        if z.testzip():
            raise ValueError("Invalid ZIP")
        z.extractall(tmp)
        root = Path(tmp) / prefix
        expected = {"zy-ai4bio"} | {p.parent.name for p in (ROOT / "skills").glob("*/SKILL.md")}
        target = Path(tmp) / "installed"
        subprocess.run([sys.executable, "-B", str(root / "scripts/install_skills.py"),
                        "--target", str(target)], cwd=root, check=True)
        actual = {p.parent.name for p in target.glob("*/SKILL.md")}
        if expected != actual:
            raise ValueError(f"Skills differ: {expected ^ actual}")
        for p in ("netpharm-analysis/scripts/plots.py", "zy-ai4bio/scripts/ligplus.py",
                  "diffdock/scripts/ligplus.py", "gnina-dock/scripts/ligplus.py"):
            if not (target / p).is_file():
                raise ValueError("Missing " + p)
        print(f"Installed {len(actual)} skills from the archive in an isolated directory")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tag-only", action="store_true")
    ap.add_argument("--out", type=Path, default=ROOT / "dist")
    args = ap.parse_args()
    commit = git("rev-parse", "HEAD")
    tag = version(git("show", f"{commit}:{ROUTER}"))
    if args.tag_only:
        print(tag)
        return
    if git("status", "--porcelain", "--untracked-files=no"):
        raise SystemExit("Commit tracked changes before packaging")
    title, body = release_text(git("show", f"{commit}:docs/releases/{tag}.md"), tag, commit)
    dest = args.out.resolve()
    dest.mkdir(exist_ok=True, parents=True)
    prefix = f"ZY-AI4Bio-Skill-{tag}"
    archive = dest / f"{prefix}.zip"
    subprocess.run(["git", "-c", "core.autocrlf=false", "archive", "--format=zip",
                    f"--prefix={prefix}/", "-o", str(archive), commit, "--",
                    "README.md", "LICENSE", "SKILL.md", "skills", "zy-ai4bio", "scripts",
                    "tests", "docs", "agents", "assets", "config"], cwd=ROOT, check=True)
    check_bundle(archive, prefix)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    archive.with_suffix(".zip.sha256").write_bytes(f"{digest}  {archive.name}\n".encode("ascii"))
    (dest / "title.txt").write_text(title, encoding="utf-8")
    (dest / "notes.md").write_text(body, encoding="utf-8")
    print(archive.name, digest)


if __name__ == "__main__":
    main()
