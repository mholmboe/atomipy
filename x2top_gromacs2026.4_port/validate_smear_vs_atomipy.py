import sys, re
sys.path.insert(0,'/Users/miho0052/Dropbox/Coding/Windsurf/atominpython')
import atomipy as ap
pdb, n2t, top = sys.argv[1:4]
# n2t: element type charge mass cn ...
tbl={}
for l in open(n2t):
    if l.startswith(';') or not l.strip(): continue
    f=l.split(); tbl[f[1]]=float(f[2])
atoms,Box=ap.import_pdb(pdb)
_t=[];_sec=None
for _l in open(top):
    _s=_l.split(';')[0].strip()
    if _s.startswith('['): _sec=_s.strip('[] ').lower(); continue
    if _sec=='atoms' and _s: _t.append(_s.split()[1])
assert len(_t)==len(atoms)
for a,t in zip(atoms,_t): a['type']=t
cat=[k for k in tbl if not k.lower().startswith('o')]
atoms,_,_=ap.bond_angle(atoms,Box,rmaxH=1.2,rmaxM=2.45)
atoms=ap.charge_minff(atoms,Box,cat,[tbl[k] for k in cat])
q_ref=[a['charge'] for a in atoms]
# x2top top: [ atoms ] section
q_x=[];sec=None
for l in open(top):
    s=l.split(';')[0].strip()
    if s.startswith('['): sec=s.strip('[] ').lower(); continue
    if sec=='atoms' and s:
        f=s.split(); q_x.append(float(f[6]))
assert len(q_x)==len(q_ref),(len(q_x),len(q_ref))
d=[abs(a-b) for a,b in zip(q_ref,q_x)]
print(f"atoms={len(d)}  max|dq|={max(d):.2e}  total atomipy={sum(q_ref):.5f} x2top={sum(q_x):.5f}")
# distinct oxygen charges
from collections import Counter
c=Counter((a['type'],round(q,3)) for a,q in zip(atoms,q_x) if a['type'].lower().startswith('o'))
print("  O types/charges (x2top):",dict(c))
