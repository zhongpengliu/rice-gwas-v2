"""从当前 Pixi 工作区使用另一个命名环境，保留真实退出码和各工具的原始日志。"""
from pathlib import Path
import subprocess
import sys


def tool(environment,argv,folder,log):
    software=Path(sys.prefix).resolve().parents[2]
    if Path(sys.prefix).resolve()!=software/".pixi/envs/analysis":
        raise ValueError("请用锁定的 analysis 环境运行")
    pixi=Path.home()/".pixi/bin/pixi"
    command=[pixi,"run","--manifest-path",software/"pixi.toml","--as-is","--offline","--no-config",
             "--clean-env","-e",environment,Path(sys.prefix)/"bin/bash","-c",'cd "$1" && shift && exec "$@"',"run",folder,*argv]
    with (folder/log).open("xb") as f:
        result=subprocess.run(list(map(str,command)),stdout=f,stderr=subprocess.STDOUT,cwd=folder)
    if result.returncode:
        with (folder/log).open("rb") as f:
            f.seek(max(0,(folder/log).stat().st_size-1100))
            detail=f.read().decode(errors="replace")
        raise RuntimeError(f"{argv[0]} 退出 {result.returncode}，见 {folder/log}\n{detail}")


def plink(prefix,nchrom,args,output,env="genotype"):
    """固定 ALT 为 A1。单任务两线程，PLINK 内存上限单位为 MiB。"""
    tool(env,["plink","--bfile",prefix,"--chr-set",nchrom,"no-x","no-y","no-xy","no-mt",
              "--keep-allele-order","--threads",2,"--memory",1024,*args,"--out",output],
         output.parent,output.name+".stdout")
