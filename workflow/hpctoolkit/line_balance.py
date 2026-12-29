"""line_balance.py <case dir>: time along the lines for each rank, and the waiting split into uneven total work and the rest (STATUS.md 11.49 items 150, 154)."""
import sys,os,re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import hpcdb_report as H, numpy as np
from collections import defaultdict
d=sys.argv[1]; m=H.Meta(d+'/hpctoolkit-database/meta.db'); P=H.read_profiles(d+'/hpctoolkit-database/profile.db',m)
ex=next(v for (n,s),v in m.metrics.items() if n.startswith('REALTIME') and s=='execution')
kids=defaultdict(list)
for c,p in m.parent.items(): kids[p].append(c)
def anc(c):
    while c: 
        yield c; c=m.parent.get(c,0)
memo={}
def info(c):
    if c in memo: return memo[c]
    fs=[m.name[x] for x in anc(c) if m.kind[x]=='function']; ln=any(re.search(r'gradientLine\w*::(trace|follow|march|advance|walk)',f) for f in fs); mp=any(H.is_mpi(m.module[x]) for x in anc(c)); 
    fit=any('tangentialInterfaceFit' in f for f in fs)
    memo[c]=(ln,mp,fit); return memo[c]
L=defaultdict(float);W=defaultdict(float);F=defaultdict(float);T=defaultdict(float); oth=defaultdict(float)
for ident,vals,idx in P:
    if ident.get('THREAD',(0,0))[0]: continue
    r=ident['RANK'][0] if 'RANK' in ident else 0; v={c:a for c,a in H.per_ctx(vals,idx,ex).items() if c in m.parent}
    for c,a in v.items():
        s=a-sum(v.get(k,0) for k in kids[c])
        if s<=1e-9: continue
        ln,mp,fit=info(c); T[r]+=s
        if ln: (W if mp else L)[r]+=s
        elif fit and not mp: F[r]+=s
a=np.array([L[r] for r in sorted(T)]); f=np.array([F[r] for r in sorted(T)]); t=np.mean(list(T.values()))
print(os.path.basename(os.path.dirname(d)), 'wall %.1f'%t)
print('  lines work per rank', np.round(a,1), 'mean %.1f max %.1f; waiting mean %.1f; total uneven part (max-mean) %.1f = %.1f %% of the wall; rest of the waiting %.1f = %.1f %%'%(a.mean(),a.max(),np.mean([W[r] for r in T]),a.max()-a.mean(),100*(a.max()-a.mean())/t,np.mean([W[r] for r in T])-(a.max()-a.mean()),100*(np.mean([W[r] for r in T])-(a.max()-a.mean()))/t))
print('  fit work per rank mean %.1f max %.1f'%(f.mean(),f.max()))
