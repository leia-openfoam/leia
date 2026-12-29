#!/usr/bin/env python3
"""sheet_thickness.py DIR: volume of the exact phase at T/2 in parts thinner than d (V1 of PREREGISTRATION.md).
Input DIR/fine512.u8 (deform_proto truth). A part is thicker than d if a ball of diameter d fits into the phase there
(morphological opening of the 512^3 phase, Euclidean distance). Prints d in units of 1/512, the share, and the local exponent."""
import sys, numpy as np
from scipy.ndimage import distance_transform_edt as edt
S=512; a=np.memmap(sys.argv[1]+"/fine512.u8",dtype=np.uint8,mode="r").reshape(S,S,S)>127
i=np.where(a.any((1,2)))[0],np.where(a.any((0,2)))[0],np.where(a.any((0,1)))[0]
m=np.pad(np.asarray(a[i[0][0]:i[0][-1]+1,i[1][0]:i[1][-1]+1,i[2][0]:i[2][-1]+1]),2)
print("box",m.shape,"phase cells",m.sum()); D=edt(m).astype(np.float32); V=m.sum(); out=[]
for d in (2,3,4,6,8,10,12,14,16,20,24,28,32,40):
    r=d/2; core=D>=r; b=edt(~core).astype(np.float32)<=r-0.5 if core.any() else core      # a voxel is half a cell inside its ball
    out.append((d,1-(b&m).sum()/V)); p=np.log(out[-1][1]/out[-2][1])/np.log(out[-1][0]/out[-2][0]) if len(out)>1 and out[-2][1]>0 else float("nan")
    print(f"d = {d}/512: share of the volume in thinner parts {out[-1][1]:.4f}  local exponent {p:.2f}",flush=True)
