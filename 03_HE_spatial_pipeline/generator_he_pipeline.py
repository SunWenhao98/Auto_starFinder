"""Generate a reviewable Bash submission file. No scheduler calls in this process."""
import argparse
from configparser import ConfigParser
from dataclasses import dataclass
from pathlib import Path
from shlex import quote


@dataclass(frozen=True)
class StepSpec:
    name: str
    array_key: str
    options: tuple


STEP_SPECS = {
    "001": StepSpec("he_sample", "sample_ids", (("step001_through","through"), ("holdout_dir","holdout_dir"))),
    "004": StepSpec("he_holdout", "plate_ids", (("step004_source_cases","source_cases"),)),
    "002": StepSpec("he_review", "sample_ids", (("step002_source_cases","source_cases"),
                                               ("step002_review_profile","review_profile"),
                                               ("step002_through","through"), ("holdout_dir","holdout_dir"))),
    "003": StepSpec("he_summary", "", (("step003_case_sources","case_sources"),)),
}
COMMON = ("script_dir", "config_root", "profile", "run_dir", "conda_sh", "env_root")


def load_config(path):
    config = ConfigParser()
    with path.open(encoding="utf-8-sig") as handle:
        config.read_file(handle)
    return config


def render_submission_script(config):
    lines = ["#!/usr/bin/env bash", "set -euo pipefail"]
    for index, section in enumerate(sorted(k for k in config.sections() if k.startswith("JOB_")), 1):
        job = config[section]
        ids = {}
        for step, spec in STEP_SPECS.items():
            if not job.getboolean("run_" + step):
                continue
            prefix = "step" + step + "_"
            variable = f"JOB_{index:03d}_{step}"
            log = Path(job["run_dir"]) / f"logs{step}_{spec.name}"
            tag = "%A_%a" if spec.array_key else "%j"
            options = [(key, job[key]) for key in COMMON]
            options.extend((opt, job[key]) for key,opt in spec.options)
            flags = ["--parsable", "--chdir " + quote(job["run_dir"]), "-J " + spec.name,
                     "-o " + quote(str(log/(tag+".out"))), "-e " + quote(str(log/(tag+".err"))),
                     "-p " + quote(job[prefix+"partition"]), "-c " + quote(job[prefix+"cpus"]),
                     "--time=" + quote(job[prefix+"time"])]
            keys = [k.strip() for k in job[spec.array_key or "sample_ids"].split(",") if k.strip()]
            options.append(("plates" if step == "004" else "samples", ",".join(keys)))
            if spec.array_key:
                offset = job.getint(prefix+"offset")
                flags.append(f"--array=1-{len(keys)-offset}%{job.getint(prefix+'parallel_tasks')}")
                options.append(("offset", str(offset)))

            # Only link producers in this JOB. Existing evidence may be supplied explicitly.
            parents = []
            if step == "004" and not job["step004_source_cases"] and "001" in ids:
                parents.append(ids["001"])
            if step == "002":
                if "004" in ids and job["step002_through"] == "release":
                    options.append(("use_run_holdout","true"))
                    parents.append(ids["004"])
                if "001" in ids and not job["step002_source_cases"] and (
                        not parents or job["step004_source_cases"]):
                    parents.append(ids["001"])
            if step == "003":
                if not job["step003_case_sources"]:
                    source = "002" if "002" in ids else "001"
                    if source in ids:
                        if job[f"step{source}_through"] != "release":
                            raise ValueError(f"{section} 003 requires released data from {source}")
                        parents.append(ids[source])
                    options.append(("source", "reviews" if source == "002" else "cases"))
            if parents:
                flags.append('--dependency=afterok:"' + ":".join(parents) + '"')
            command = flags + [quote(job["script_" + step])]
            command.extend("--" + key + " " + quote(value) for key,value in options)
            lines.extend(["", "echo " + quote(section + " " + spec.name + " " + job["run_dir"]),
                          "mkdir -p -- " + quote(str(log)),
                          variable + "_OUT=$(sbatch \\\n    " + " \\\n    ".join(command) + ")",
                          variable + "_ID=" + '"${'+variable+'_OUT%%;*}"',
                          'echo "' + variable + '_ID=${' + variable + '_ID}"'])
            ids[step] = "${" + variable + "_ID}"
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--overwrite", action="store_true", help="Allow replacing the generated script only")
    args = parser.parse_args()
    script = render_submission_script(load_config(args.config))
    with args.output.open("w" if args.overwrite else "x", encoding="utf-8") as dest:
        dest.write(script)
    print("Generated", args.output, "submissions", script.count("$(sbatch "), "no jobs submitted")
