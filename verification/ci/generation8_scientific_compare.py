from pathlib import Path
import json,hashlib,sys
p=Path(sys.argv[1]);expect=json.loads(Path(sys.argv[2]).read_text());out={}
for t,row in expect.items():
 for f,h in row['files'].items():
  a,b=(p/f'replay-{r}'/f't{t}'/f for r in (1,2))
  if not a.exists() or not b.exists():out[f'{t}/{f}']={'missing':True};continue
  x,y=(hashlib.sha256(q.read_bytes()).hexdigest() for q in (a,b));out[f'{t}/{f}']={'expected':h,'replay1':x,'replay2':y,'repeat_exact':x==y,'qualified_exact':x==y==h}
p.joinpath('science_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print('files',len(out),'replay-exact',sum(v.get('repeat_exact',False) for v in out.values()),'original-exact',sum(v.get('qualified_exact',False) for v in out.values()),'missing',sum(v.get('missing',False) for v in out.values()))
for k,v in out.items():
 if not v.get('qualified_exact',False):print('DIFF',k,v)
assert all(v.get('qualified_exact',False) for v in out.values())
