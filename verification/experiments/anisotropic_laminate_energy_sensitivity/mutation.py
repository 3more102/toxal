"""Negative controls: independent oracle must reject corrupt nonzero derivatives."""
from pathlib import Path
import csv,shutil,subprocess,sys
base=Path(sys.argv[1]);out=Path(sys.argv[2]);assert not out.exists();out.mkdir()
oracle=Path(__file__).with_name('oracle.py')
for label,column in [('tensor','dxx'),('fraction','insertion'),('relative','relative_weight')]:
 dest=out/label;shutil.copytree(base,dest)
 p=dest/'derivatives.csv'
 rows=list(csv.DictReader(p.open()));r=next(x for x in rows if abs(float(x[column]))>.01);r[column]='0'
 with p.open('w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 proc=subprocess.run([sys.executable,str(oracle),str(dest)],capture_output=True,text=True)
 assert proc.returncode!=0 and 'AssertionError' in proc.stderr,(label,proc.returncode)
 (out/f'{label}.log').write_text(proc.stdout+proc.stderr)
 print(label,'corrupted derivative rejected')
