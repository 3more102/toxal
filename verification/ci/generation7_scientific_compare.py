#!/usr/bin/env python3
import hashlib,json,sys
from pathlib import Path
expected=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);count=0
for row in expected:
 rel=Path(f't{row["track"]:02d}')/row['path'];paths=[out/f'science-{r}'/rel for r in [1,2]]
 for p in paths:
  h=hashlib.sha256(p.read_bytes()).hexdigest();assert h==row['sha256'],(p,h,row['sha256'])
 count+=1
print(f'{count} deterministic science artifacts match both actual integrated replays and original qualified track evidence')
