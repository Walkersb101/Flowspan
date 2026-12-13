# /// script
# requires-python = ">=3.9"
# dependencies = ["clang-format==19.1.7"]
# ///
"""Format all project C++ files, including new files that are not yet staged."""
import argparse
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--check", action="store_true", help="report differences without writing files")
args = parser.parse_args()
files = sorted(path for folder in ("apps", "include", "src", "tests")
               for path in (root / folder).rglob("*")
               if path.suffix in {".cpp", ".hpp", ".cc", ".h", ".cxx", ".hxx"})
mode = ["--dry-run", "--Werror"] if args.check else ["-i"]
subprocess.run(["clang-format", "--style=file", *mode, *files], cwd=root, check=True)
