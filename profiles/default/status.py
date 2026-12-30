"""将 Slurm 作业状态转换为 cluster-generic 需要的一行文本。只读，不生成状态文件。"""
import subprocess
import sys
import time

job = sys.argv[1].split(";")[0]
if not job.isdigit():
    raise SystemExit("Slurm 作业号无效")

# 只有作业整体完成且退出码为 0 才报告成功。新作业可能稍后才进入 sacct。
for attempt in range(3):
    lines = subprocess.check_output([
        "sacct", "-X", "-n", "-P", "-j", job,
        "--format=JobIDRaw,State,ExitCode"], universal_newlines=True)
    rows = [s.split("|") for s in lines.splitlines() if s.startswith(job + "|")]
    if rows:
        _, state, code = rows[-1]
        if state == "COMPLETED" and code == "0:0":
            print("success")
        elif state in {"PENDING", "CONFIGURING", "RUNNING", "COMPLETING", "REQUEUED",
                       "RESIZING", "SUSPENDED", "REQUEUE_HOLD", "SIGNALING", "STAGE_OUT"}:
            print("running")
        else:
            print("failed")
        break
    if subprocess.check_output(["squeue", "-h", "-j", job, "-o", "%i"],
                               universal_newlines=True).strip():
        print("running")
        break
    time.sleep(1)
else:
    raise SystemExit("Slurm 查不到作业 " + job)
