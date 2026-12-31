import subprocess,resource,time,sys
from pathlib import Path
binary,out=sys.argv[1:]
p=Path(out);p.mkdir(exist_ok=True,parents=True)
t=time.perf_counter();subprocess.run([binary,out],check=True)
u=resource.getrusage(resource.RUSAGE_CHILDREN)
(p/'process-cost.txt').write_text(f'wall_seconds={time.perf_counter()-t:.9f}\nchild_user_seconds={u.ru_utime}\nchild_sys_seconds={u.ru_stime}\nchild_maxrss_kib={u.ru_maxrss}\n')
