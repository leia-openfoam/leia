#!/usr/bin/env python3
"""Read out the tensor of second moments on cubic reference-map runs."""
import sys
import numpy as np
from astra_graph import indicator, ls_grad


def main(n,root):
    ij=list(zip(*np.triu_indices(3)))
    counts=np.fromfile(f"{root}/astra-exact384-{n}.bin",dtype=np.uint64).reshape((2,n,n,n))
    for j,time in enumerate(("half","end")):
        data=np.fromfile(f"{root}/astra-graph{n}-pairTensor-{time}.bin").reshape((5,n,n,n))
        exact,direct=data[:2]
        x=np.moveaxis(data[2:],0,-1)
        g=(x-.35)/.15
        mapped=.075*(np.sum(g*g,axis=-1)-1)
        cov=np.zeros(mapped.shape+(3,3))
        for k,(a,b) in enumerate(ij):
            y=np.fromfile(f"{root}/astra-moment{n}-{k+3}-{time}.bin").reshape((2,n,n,n))
            cov[...,a,b]=cov[...,b,a]=(y[1]-x[...,a]*x[...,b])/.3
        trace=np.trace(cov,axis1=-1,axis2=-2)
        err=np.mean(abs(trace+mapped-direct))
        print("trace defect",err)
        assert err<1.e-12
        pull=np.stack([np.moveaxis(ls_grad(y),0,-1) for y in data[2:]],axis=-2)
        gram=pull@np.swapaxes(pull,-2,-1)
        blend=np.eye(3)-np.linalg.inv(np.eye(3)+gram)
        def pair(a,b):
            return np.einsum("...ij,...ij->...",a,b)
        normal=g[...,None]*g[...,None,:]/np.sum(g*g,axis=-1)[...,None,None]
        sq=np.sum(ls_grad(mapped)**2,axis=0)
        tangent=np.eye(3)-normal
        rn = pair(normal,gram)
        rt = pair(tangent,gram)/2
        fn,ft = rn/(1+rn),rt/(1+rt)
        wn,wt = pair(normal,blend),pair(tangent,blend)/2
        sn,st = pair(cov,normal),pair(cov,tangent)
        directWeight = sq/(1+sq)
        arms={"radial":mapped+sn*fn+st*ft,
              "separate":mapped+sn*wn+st*wt,
              "linearNormal":mapped+sn*wn+st*directWeight,
              "linearTangent":mapped+sn*directWeight+st*ft,
              "curvature":mapped+st*ft,
              "tangentFit":mapped+pair(cov,tangent@blend@tangent),
              "tangentScalar":mapped+pair(cov,tangent)*sq/(1+sq),
              "normalGraph":direct-pair(cov,normal)/(1+sq),
              "normalMatrix":direct-pair(cov,normal)*(1-pair(normal,blend)),
              "scalarFit":mapped+sq/(1+sq)*trace,
              "tensor":mapped+pair(cov,blend),
              "normal":mapped+pair(cov,normal),
              "tangent":direct-pair(cov,normal),
              "unitNormal":mapped+pair(normal,blend)*trace}
        for key,p in arms.items():
            w=((p<0)&(exact>=0)).sum(),((p>=0)&(exact<0)).sum()
            delta=indicator(p)/(4*np.pi*.15**3/3*n**3)-counts[j].T/counts[j].sum()
            print(n,time,key,*w,"%.6f %.6f %.6f"%(np.maximum(delta,0).sum(),
                  np.maximum(-delta,0).sum(),np.abs(delta).sum()),flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]),sys.argv[2])
