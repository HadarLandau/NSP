"""Independent checks against direct periodic solves and differentiated residuals."""
from train import setup, init, predict, targets, SIZE, RIDGE, SEED
from compare import stats, pyramid, circle, METHODS, HERE
import numpy as np
import csv

def dense(data,method,J):
    """Assemble matrices using the original a,b formula and cyclic indexing."""
    x=np.array(data,copy=True)
    result={}
    for lev in range(J,0,-1):
        n=x.shape[-2]; m=n//2
        if method=='cubic':
            even=[1/8,6/8,1/8]
            odd=[.5,.5]
        else:
            if method=='frozen':
                v=1
                a,b=-5/64,-3/16
            else:
                v=np.sqrt((1+np.cos(2*np.pi/m))/2)
                t=np.sqrt(2*v+2)
                a=(2+t)*(2-v*t)/(8*v*(v-1)*t*(v+3+2*t))
                b=((v+1)*(v-2)-2*t)/(2*v*t*(v+3+2*t))
            den=4*(v+1)
            even=[a/den,(1+2*v*b+4*v*a)/den,(4*v*(1-b-2*a)-2*a+2)/den]
            even+=even[1::-1]
            odd=[(2*a*(v+1)+b)/den,((2-2*a)*(v+1)-b)/den]
            odd+=odd[::-1]
        S=np.zeros((n,m))
        for i in range(n):
            row=odd if i%2 else even
            start=i//2-(len(row)-1)//2
            # At m=4 the offsets -2 and +2 coincide on the periodic grid.
            np.add.at(S[i],(start+np.arange(len(row)))%m,row)
        rhs=np.moveaxis(x[...,::2,:],-2,0)
        y=np.linalg.solve(S[::2],rhs.reshape(m,-1)).reshape(rhs.shape)
        y=np.moveaxis(y,0,-2)
        result[lev]=x-S@y
        x=y
    return x,result

def check_transform(data,J):
    worst=0.
    for name in METHODS:
        y,d=pyramid(data,name,J)
        z,ref=dense(data,name,J)
        delta=max([np.max(abs(z-y))]+[np.max(abs(d[l]-ref[l])) for l in d])
        assert delta<4e-11,(name,delta)
        worst=max(worst,delta)
    print('Largest discrepancy versus direct solve',data.shape,'%.3g'%worst)
    return worst

def check_fit():
    rng=np.random.default_rng(101)
    centers=rng.uniform(0,10,(7,2))
    x=(centers-5)/5
    target=targets(centers)
    w=init(rng)
    loss,g,mv=setup(w,x,(target.reshape(len(x),-1)-5)/5)
    def resid(w):
        err=(predict(w,centers)-target).reshape(-1)/5
        return np.r_[np.sqrt((1-RIDGE)/err.size)*err,np.sqrt(RIDGE/w.size)*w]
    r=resid(w)
    assert abs(loss-0.5*(r@r))<1e-13
    for j in range(8):
        u,v=rng.standard_normal((2,SIZE))/np.sqrt(SIZE)
        h=1e-4
        jac=lambda a:(resid(w+h*a)-resid(w-h*a))/(2*h)
        assert abs(u@g-jac(u)@r)<1e-10
        assert abs(u@mv(v)-jac(u)@jac(v))<1e-10
    print('Gradient and damped-step matrix checks passed (undamped product).')

def main():
    check_fit()
    m=np.load(HERE/'model.npz')
    rng=np.random.default_rng(SEED)
    training=rng.uniform(0,10,(10000,2)); init(rng)
    assert np.array_equal(m['centers'][1:],rng.uniform(0,10,(1000,2)))
    assert np.unique(np.vstack([training,m['centers']]),axis=0).shape[0]==11001
    pred=predict(m['w'],m['centers'])
    assert np.allclose(pred[0],np.loadtxt(HERE/'prediction128.csv',delimiter=',',skiprows=1),rtol=0,atol=1e-11)
    check_transform(pred,5)
    x=stats(pred,5)
    assert np.max(np.abs(stats(pred-m['centers'][:,None,:],5)-x))<5e-12
    assert np.max(abs(np.loadtxt(HERE/'paired_per_center.csv',delimiter=',',skiprows=1)[:,4:]-x[1:].reshape(-1,6)))<5e-12
    for n,J in [(8,1),(128,5),(256,6)]:
        check_transform(circle(n),J)
        s=stats(circle(n),J)
        assert np.max(abs(s[:,0]))<1e-13
        cos=np.cos(2*np.pi/(4*2**np.arange(1,J+1)))
        E=1-5*(1-cos**2)**2/32
        O=cos*(1+(1-cos**2)/2)
        for l in range(J):
            frozen=abs(1-O[l]/E[l])*np.prod(1/E[l+1:])
            assert np.max(abs(s[l,1]-np.array([frozen/2,frozen])))<1e-13
            maximum=(1-cos[l])**2/(1+cos[l]**2)*np.prod(2/(1+cos[l+1:]**2))
            assert np.max(abs(s[l,2]-np.array([maximum/2,maximum])))<1e-13
    assert abs(stats(circle(8),1)[0,1,0]-(1-80*np.sqrt(2)/123)/2)<1e-13
    allvals=x[1:,:,:,0]
    means=allvals.mean(axis=0)
    cnt=np.sum(allvals[:,:,:1]<allvals[:,:,1:],axis=0)
    contrast=np.loadtxt(HERE/'contrast.csv',skiprows=1,delimiter=',')
    assert np.allclose(contrast,np.column_stack([4*2**np.arange(1,6),means[:,1:]/means[:,:1],cnt]),rtol=0,atol=1e-11)
    assert cnt[0,0]==1000
    assert abs(contrast[0,1]-7.81049)<1e-6
    assert np.max(abs(contrast[2:,1]-1))<.0006
    print('Exact-circle, paired summary, translation and split checks passed.')
    logs=list(csv.DictReader((HERE/'training_log.csv').open()))
    assert len(logs)==35 and all(float(b['half_loss'])<float(a['half_loss']) for a,b in zip(logs,logs[1:]))
    print('All 35 accepted updates decrease the objective.')
if __name__=='__main__':
    main()
