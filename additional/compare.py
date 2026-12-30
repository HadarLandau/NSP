"""Grid formulas from the saved Table 1 implementation, for independent audit runs."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
import argparse,csv
from pathlib import Path
HERE=Path(__file__).resolve().parent
METHODS=('trigonometric','frozen','cubic')

def rows(n,scheme):
    """Offsets -2..2 and -1..2, respectively, relative to coarse site j."""
    if scheme=='cubic':
        return np.array([0,1,6,1,0])/8,np.array([0,1,1,0])/2
    assert scheme in METHODS
    v=np.cos(2*np.pi/n) if scheme=='trigonometric' else 1.
    r=np.sqrt(2*(1+v))
    p=1/(8*v*(1+v))
    q=(r*r+2*r+2)/(4*r**3*(r+2)**2*(r*r-2))
    e=4*v*v*q
    return np.array([-q,e,1-2*e+2*q,e,-q]),np.array([-p,.5+p,.5+p,-p])

def pyramid(samples,scheme,depth):
    x=np.array(samples,dtype=float,copy=True)
    assert x.shape[-1]==2 and x.shape[-2]%(2**depth)==0
    details={}
    for level in range(depth,0,-1):
        n=x.shape[-2]
        a,b=rows(n,scheme)
        omega=2*np.pi*np.arange(n//2)/(n//2)
        sym=a[2]+2*a[1]*np.cos(omega)+2*a[0]*np.cos(2*omega)
        assert sym.min()>0.49
        coarse=np.fft.ifft(np.fft.fft(x[...,::2,:],axis=-2)/sym[:,None],axis=-2).real
        d=x.copy()
        for parity,row,offset in [(0,a,-2),(1,b,-1)]:
            d[...,parity::2,:]-=sum(float(val)*np.roll(coarse,-j,axis=-2)
                                      for j,val in enumerate(row,offset))
        assert np.max(np.abs(d[...,::2,:]))<2e-12
        details[level]=d
        x=coarse
    return x,details

def stats(x,depth):
    data={}
    for method in METHODS:
        _,d=pyramid(x,method,depth)
        values=[np.linalg.norm(d[k],axis=-1) for k in range(1,depth+1)]
        data[method]=np.stack([np.stack([a.mean(axis=-1),a.max(axis=-1)],axis=-1)
                               for a in values],axis=-2)
    return np.stack(list(data.values()),axis=-2)  # (..., level, method, statistic)

def circle(n):
    a=2*np.pi*np.arange(n)/n
    return np.column_stack((np.cos(a),np.sin(a)))

