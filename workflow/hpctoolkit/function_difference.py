"""fdiff.py [-c|-i] <db case dirs>: own time outside MPI by function (default) or by (function <- nearest leia/solver caller) (-c); HW metrics with -m NAME"""
import sys,os,re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import hpcdb_report as H
from collections import defaultdict
a=sys.argv[1:]; mode=''; met='REALTIME'
if a[0]=='-c': mode='c'; a=a[1:]
if a[0]=='-m': met=a[1]; a=a[2:]
res=[]
for d in a:
    m=H.Meta(d+'/hpctoolkit-database/meta.db'); P=H.read_profiles(d+'/hpctoolkit-database/profile.db',m)
    ks=[k for k in m.metrics if met.lower() in k[0].lower() and k[1]=='execution']
    if not ks: print('metrics',sorted({n for n,_ in m.metrics})); sys.exit()
    ex=m.metrics[ks[0]]; kids=defaultdict(list)
    for c,p in m.parent.items(): kids[p].append(c)
    key={}
    def K(c):
        if c in key: return key[c]
        fs=[];x=c;mp=False
        while x:
            if m.kind[x]=='function': fs.append((m.name[x],m.module[x])); mp=mp or H.is_mpi(m.module[x])
            x=m.parent.get(x,0)
        if mp: k=None
        elif not fs: k='?'
        elif mode=='c':
            up=next((f for f in fs if f[1].startswith(('libleia','leiaSemi')) and not re.search(r'multiply|dot<|::typeName|GeometricField|tmp<|resize|operator|Field<',f[0])),fs[-1]); k=re.sub(r'Foam::','',up[0]).split('(')[0]
        else: k=re.sub(r'Foam::','',fs[0][0])[:95]+' {'+fs[0][1][:22]+'}'
        key[c]=k; return k
    r=defaultdict(float)
    for ident,vals,idx in P:
        if ident.get('THREAD',(0,0))[0]: continue
        v={c:x for c,x in H.per_ctx(vals,idx,ex).items() if c in m.parent}
        for c,x in v.items():
            s=x-sum(v.get(k,0) for k in kids[c])
            if s>0:
                k=K(c)
                if k: r[k]+=s
    res.append(r)
ks=sorted(set().union(*res),key=lambda k:-(res[-1].get(k,0)-res[0].get(k,0)))
print('sum',*['%.4g'%sum(r.values()) for r in res])
for k in ks[:34]: print(' '.join('%8.3g'%r.get(k,0) for r in res),k)
