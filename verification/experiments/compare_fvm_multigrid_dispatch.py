"""Compare two Release layered-heat executables on one Linux CPU."""
import argparse
import csv
import os
import resource
import statistics
import subprocess
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--frontier", action="store_true", help="compare four pairs at 96^3 cells")
config = parser.parse_args()
resource.setrlimit(resource.RLIMIT_AS, (512 * 1024**2,) * 2)
def sample(tag, n, mode):
    exe = f"./{tag}"
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        pid = os.posix_spawn(exe, [exe, str(n), mode, "--fingerprint"], os.environ, file_actions=[
            (os.POSIX_SPAWN_DUP2, out.fileno(), 1), (os.POSIX_SPAWN_DUP2, err.fileno(), 2)])
        _, status, usage = os.wait4(pid,0)
        assert os.waitstatus_to_exitcode(status)==0
        out.seek(0); err.seek(0)
        return out.read().decode(), err.read().decode(), usage.ru_maxrss

with open("paired.csv", "w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["n","rep","before_s","after_s","paired_ratio","before_RSS_KiB","after_RSS_KiB","field_digest","iterations","max_error_K"])
    for n,reps in ([(96,4)] if config.frontier else [(48,6),(72,4)]):
        a, b, ratios = [], [], []
        for rep in range(reps):
            results = {}
            for mode in ("before", "after") if rep%2==0 else ("after","before"):
                stdout, stderr, rss = sample(mode,n,"mg")
                fields = stdout.strip().split(",")
                wall = float(fields.pop(3))
                results[mode] = (wall,fields,stderr.strip(),rss)
            before,after = results["before"],results["after"]
            assert before[1:3] == after[1:3], (n, before, after)
            a.append(before[0]); b.append(after[0]); ratios.append(b[-1]/a[-1])
            writer.writerow([n,rep,a[-1],b[-1],ratios[-1],before[-1],after[-1],before[2],before[1][3],before[1][5]])
            file.flush()
        print(n,"reps",reps,"before",statistics.median(a),"after",statistics.median(b),
              "paired_reduction",1-statistics.median(ratios),"wins",sum(r<1 for r in ratios),flush=True)
for n, mode in [(8,"capped"),(8,"ic0")]:
    runs = [subprocess.run([f"./{tag}",str(n),mode,"--fingerprint"], check=True, capture_output=True,text=True) for tag in ("before","after")]
    a,b = [r.stdout.strip().split(",") for r in runs]
    if mode!="capped":
        a.pop(3); b.pop(3)
    assert a==b and runs[0].stderr==runs[1].stderr
    print("control",n,mode,runs[0].stderr.strip())
