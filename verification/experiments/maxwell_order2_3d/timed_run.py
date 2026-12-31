import subprocess,sys,time,resource
start=time.perf_counter();p=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN)
print(f'wall_seconds={time.perf_counter()-start:.6f} max_child_rss_kib={u.ru_maxrss}',file=sys.stderr);raise SystemExit(p.returncode)
