"""逐步执行已适配的任务。每次只运行一个样本，子进程错误直接传递。"""
import json
import os
from pathlib import Path
import shlex
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]


def command(step, env_root):
    env = env_root / step.environment
    if step.module == "Probe.java":
        return [str(env/"bin/java"), "-XX:ActiveProcessorCount=4", "-Xmx4g", "-cp",
                str(env/"opt/bftools/bftools/bioformats_package.jar"),
                str(ROOT/"heflow/registration/Probe.java"), *step.options]
    return [str(env/"bin/python"), "-B", "-u", "-m", "heflow."+step.module,
            "--input_dir", "inputs", "--output_dir", step.stage, *step.options]


def execute(tasks, output, env_root):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               PYTHONPATH=str(ROOT))
    # 保持 stdout 实时。一次写出小型命令清单，避免共享存储逐条 flush 出现空字节。
    records = []
    try:
        for order, step in enumerate(tasks, 1):
            # 两种 overview 共用目录，整个样本输出已独占创建。
            (output/step.stage).mkdir(exist_ok=True)
            argv = command(step, env_root)
            print(f"[{order}/{len(tasks)}] {step.stage}", shlex.join(argv), flush=True)
            start = time.monotonic()
            result = subprocess.run(argv, cwd=output, env=env)
            records.append(json.dumps(dict(order=order, stage=step.stage, module=step.module,
                                      environment=step.environment, argv=argv, cwd=str(output),
                                      exit_code=result.returncode, seconds=round(time.monotonic()-start,3)),
                                 ensure_ascii=False) + "\n")
            result.check_returncode()
    finally:
        with (output/"commands.jsonl").open("x", encoding="utf-8") as log:
            log.write("".join(records))
