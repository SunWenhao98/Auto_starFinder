"""Exercise the actual module parsers in each environment without scientific inputs."""
import argparse
import contextlib
import io
from pathlib import Path
import runpy
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from heflow.adapter import IMAGE, RNA, stages

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--environment", choices=[IMAGE, RNA], required=True)
args = parser.parse_args()
modules = set()
for method, refinement in (("pair","green"), ("geometry","dense")):
    config = dict(initial_method=method, refinement=refinement, scan="dummy", vsi="dummy")
    for job in stages(config, "release", "dummy"):
        if job.environment == args.environment:
            modules.add(job.module)
if args.environment == IMAGE:
    modules.add("molecules.holdout")
for module in sorted(modules):
    sys.argv = [module, "--help"]
    capture = io.StringIO()
    try:
        with contextlib.redirect_stdout(capture):
            runpy.run_module("heflow."+module, run_name="__main__")
    except SystemExit as exc:
        if exc.code != 0:
            raise
    else:
        raise AssertionError(module)
    assert "--output_dir" in capture.getvalue()
    print("HELP OK",module)
