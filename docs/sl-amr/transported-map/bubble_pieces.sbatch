#!/bin/bash
#SBATCH -J map-pieces -A special00005 -n 1 -c 16 --mem-per-cpu=2500 -t 00:20:00 -o pieces.%j.out -e pieces.%j.err
# Number of gas and of liquid pieces of the skirted bubble over time, next to the gas volume: does the false gas start with a change of the topology?
# Gas is psi < 0. Pieces by face neighbours. Box 1 x 2 x 1 of N x 2N x N cubes, one block, x runs fastest. "small" = cells outside the largest piece.
# needs scipy: PYTHON=<interpreter> sbatch bubble_pieces.sbatch
S=${STUDIES:-/work/scratch/tm83tomy/leia-p2/studies/slAmr}
${PYTHON:-python3} - "$S" <<'P'
import sys,os,re,numpy as np
from multiprocessing import Pool
from scipy.ndimage import label
S=sys.argv[1]
def read(f,n):
    b=open(f,'rb').read(); i=b.index(b'internalField'); m=re.compile(rb'nonuniform\s+List<scalar>\s*(\d+)\s*\(').search(b,i); assert int(m[1])==n
    return np.frombuffer(b,'<f8',n,m.end()) if re.search(rb'format\s+binary',b[:2000]) else np.array(b[m.end():b.index(b')',m.end())].split(),float)
def one(a):
    N,t=a; d=f'{S}/p2BubbleBN{N}/risingBubble3D_00000/{t}/'; n=2*N**3
    f=next((d+x for x in ('psi','psi.orig') if os.path.exists(d+x)),None)
    if f is None: return N,float(t),None
    p=read(f,n).reshape(N,2*N,N); r=[]
    for q in (p<0,p>=0):
        l,k=label(q); c=np.sort(np.bincount(l.ravel())[1:])[::-1]; r+=[k,int(c[1:].sum())]
    return N,float(t),r+[int((p<0).sum())/N**3]
if __name__=='__main__':
    J=[(N,t) for N in (48,64,96,128) for t in os.listdir(f'{S}/p2BubbleBN{N}/risingBubble3D_00000') if re.fullmatch(r'[0-9.]+',t)]
    with Pool(16) as P: R=sorted(P.map(one,J,1),key=lambda r:(r[0],r[1]))
    v0={}
    print('N t gasPieces smallGasCells liquidPieces smallLiquidCells cellCountVolumeChange%')
    for N,t,r in R:
        if r is None: print(N,t,'no psi'); continue
        v0.setdefault(N,r[4]); print(N,'%.2f'%t,*r[:4],'%+.2f'%(100*(r[4]/v0[N]-1)))
P
echo END
