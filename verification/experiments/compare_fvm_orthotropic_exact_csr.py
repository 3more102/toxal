"""Requalify combined exact CSR optimizations on graded orthotropic FVM, Linux."""
import csv
from pathlib import Path
import os
import resource
from statistics import median
import subprocess
import sys
import tempfile

paths = {tag: str(Path(exe).resolve()) for tag, exe in zip(("before","after"),sys.argv[1:],strict=True)}
cap = 512*1024
resource.setrlimit(resource.RLIMIT_AS,(cap*1024,cap*1024))
columns = ["mode","n","cells","solve_s","iterations","true_residual","max_error_K",
           "face_x_error_W","face_y_error_W","face_z_error_W","film_power_W","net_defect_W",
           "cell_defect_W","cg_s","cg_setup_s","preconditioner_s","initial_mv_s","initial_count",
           "direction_mv_s","direction_count","true_residual_mv_s","true_residual_count"]
keycols = [*range(3),*range(4,13),17,19,21]
report = ["solve_s","cg_s","preconditioner_s","initial_mv_s","direction_mv_s","true_residual_mv_s",
          "residual_products_s","rss"]

def sample(tag,n,mode,profile=True):
    exe = paths[tag]
    argv=[exe,str(n),mode,"--fingerprint"]+(["--profile"] if profile else [])
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        pid = os.posix_spawn(exe,argv,os.environ,file_actions=[
            (os.POSIX_SPAWN_DUP2,out.fileno(),1),(os.POSIX_SPAWN_DUP2,err.fileno(),2)])
        _,status,usage = os.wait4(pid,0)
        out.seek(0); err.seek(0)
        stdout,stderr=out.read().decode().strip(),err.read().decode().strip()
        assert os.waitstatus_to_exitcode(status)==0,(argv,status,stdout,stderr)
        row, = csv.reader([stdout])
        return row,stderr,usage.ru_maxrss

with open("paired.csv","w",newline="") as f:
    writer=csv.writer(f)
    writer.writerow(["revision","pair",*columns,"field_digest","peak_RSS_KiB","virtual_cap_KiB"])
    for n,count in ((48,4),(72,4),(96,4),(112,2)):
        pairs=[]
        reference=None
        for i in range(count):
            pair={}
            for tag in (("before","after") if i%2==0 else ("after","before")):
                row,hashes,rss=sample(tag,n,"mg")
                signature=tuple(row[j] for j in keycols)+(hashes,)
                if reference is None:
                    reference=signature
                assert reference==signature,(n,tag,i)
                item=dict(zip(columns,row,strict=True),rss=rss)
                item["residual_products_s"]=float(item["initial_mv_s"])+float(item["true_residual_mv_s"])
                pair[tag]=item
                writer.writerow([tag,i,*row,hashes,rss,cap])
                f.flush()
            pairs.append(pair)
        print(n,count,"pairs; matching analytical diagnostics, iteration counts and fingerprints",flush=True)
        for metric in report:
            vals={tag:[float(r[tag][metric]) for r in pairs] for tag in paths}
            ratios=[b/a for a,b in zip(vals["before"],vals["after"],strict=True)]
            print(metric,median(vals["before"]),median(vals["after"]),
                  100*(1-median(ratios)),sum(q<1 for q in ratios),flush=True)
for n,mode in ((8,"mg"),(8,"capped"),(12,"ic0")):
    def signature(record,mode):
        row,hashes,_=record
        return (tuple(row),hashes) if mode=="capped" else (tuple(row[:3]+row[4:13]),hashes)
    runs=[sample(tag,n,mode,enabled) for tag in paths for enabled in (False,True)]
    first=signature(runs[0],mode)
    assert all(signature(r,mode)==first for r in runs),(n,mode)
    print("checked profile on/off, both builds",n,mode,first)
for tag in paths:
    p=subprocess.run([paths[tag],"8","mg","--profile","--profile"],capture_output=True,text=True)
    assert p.returncode==1 and not p.stdout and "Invalid or repeated" in p.stderr
print("Repeated-profile flag rejected without any result.")
