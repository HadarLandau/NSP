"""Generate a new, paired benchmark. This is a Python implementation, not a
reconstruction of any old MATLAB run. All points are in angular order.
Run from this folder with Python 3, NumPy and SciPy. No GPU or MATLAB needed.
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import LinearOperator, cg
import scipy
import csv

HERE=Path(__file__).resolve().parent
DIMS=(2,32,32,16,256)
SHAPES=[(m+1,n) for m,n in zip(DIMS,DIMS[1:])]
SIZE=sum(m*n for m,n in SHAPES)
SEED=20261230
EPOCHS=35
RIDGE=0.001

def unpack(w):
    i=0
    for m,n in SHAPES:
        yield w[i:i+m*n].reshape(m,n)
        i+=m*n

def stack(a):
    return np.concatenate([v.ravel() for v in a])

def init(rng):
    w=[]
    for m,n in zip(DIMS,DIMS[1:]):
        r=np.sqrt(6/(m+n))
        w.append(np.vstack((rng.uniform(-r,r,(m,n)),np.zeros(n))))
    return stack(w)

def features(w,x):
    h=[np.column_stack((x,np.ones(len(x))))]
    for a in w[:3]:
        z=np.tanh(h[-1]@a)
        h.append(np.column_stack((z,np.ones(len(z)))))
    return h

def predict(w,centers):
    a=list(unpack(w))
    return 5+5*(features(a,(centers-5)/5)[-1]@a[-1]).reshape(-1,128,2)

def targets(centers):
    t=2*np.pi*np.arange(128)/128
    return centers[:,None,:]+np.column_stack((np.cos(t),np.sin(t)))[None,:,:]

def setup(w,x,y):
    """Half loss, gradient and product by the regularized Gauss-Newton matrix.
    The last layer is linear. Its small Gram matrices avoid storing J.
    """
    a=list(unpack(w))
    h=features(a,x)
    deriv=[1-hi[:,:-1]**2 for hi in h[1:]]
    z=h[-1]
    v=a[-1]
    res=z@v-y
    c=(1-RIDGE)/res.size
    r=RIDGE/w.size
    loss=0.5*(c*np.sum(res**2)+r*(w@w))
    def adjoint(d,dv):
        g=[None,None,None,dv]
        for k in (2,1,0):
            u=d[:,:-1]*deriv[k]
            g[k]=h[k].T@u
            if k:
                d=u@a[k].T
        return stack(g)
    g=c*adjoint(res@v.T,z.T@res)+r*w
    u=v@v.T
    b=z.T@z
    def mv(t):
        da=list(unpack(t))
        dz=None
        for k in range(3):
            ds=h[k]@da[k]
            if k:
                ds+=dz@a[k][:-1]
            dz=ds*deriv[k]
        # Jt = dz @ v[:-1] + z @ da[-1]. Use associativity for J^T(Jt).
        d=dz@u[:-1]+z@(da[-1]@v.T)
        dv=(z.T@dz)@v[:-1]+b@da[-1]
        return c*adjoint(d,dv)+r*t
    return loss,g,mv

def fit(x,y,w):
    mu=1e-3
    log=[]
    loss,g,mv=setup(w,x,y)
    for epoch in range(1,EPOCHS+1):
        for attempt in range(20):
            op=LinearOperator((SIZE,SIZE),matvec=lambda s:mv(s)+mu*s,dtype=float)
            step,info=cg(op,-g,maxiter=25,rtol=1e-6,atol=0.)
            if info<0:
                raise ArithmeticError('CG breakdown')
            trial=w+step
            val,grad,prod=setup(trial,x,y)
            if val<loss:
                w=trial
                loss,g,mv=val,grad,prod
                log.append((epoch,loss,mu,attempt,info))
                print(epoch,'loss %.8g damping %.5g retries %d'%(loss,mu,attempt),flush=True)
                mu=max(1e-12,mu/3)
                break
            mu*=10
        else:
            raise ArithmeticError('LM step not accepted')
    return w,log

def main():
    print(np.__version__,scipy.__version__,SIZE)
    rng=np.random.default_rng(SEED)
    centers=rng.uniform(0,10,(10000,2))
    w0=init(rng)
    tests=np.vstack(([4.,6.],rng.uniform(0,10,(1000,2))))
    w,log=fit((centers-5)/5,(targets(centers).reshape(len(centers),256)-5)/5,w0)
    pred=predict(w,tests)
    np.savez_compressed(HERE/'model.npz',w=w,centers=tests)
    np.savetxt(HERE/'prediction128.csv',pred[0],delimiter=',',header='x,y',comments='',fmt='%.17g')
    with (HERE/'training_log.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['epoch','half_loss','mu','rejected_steps','cg_status_0_converged_positive_iteration_limit'])
        writer.writerows(log)
    print('RMS point error on (4,6)',np.sqrt(np.mean(np.sum((pred[0]-targets(tests[:1])[0])**2,axis=1))))
if __name__=='__main__':
    main()
