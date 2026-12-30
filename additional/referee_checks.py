"""Independent audit. Python 3, NumPy, SciPy. Run in a separate copy to keep original timing files."""
from compare import np, METHODS, rows, pyramid, HERE
import scipy, csv, time, platform
from scipy.ndimage import correlate1d
from pathlib import Path

def save(name,head,records):
    with (HERE/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(records)

def points(n=256,kind='quarter',amp=.3):
    i=np.arange(1,n+1)
    t=(i-n//2)*(2*np.pi/n)
    x=np.c_[np.cos(t),np.sin(t)]
    if kind=='quarter':
        mark=(i>n//4)&(i<n//2)
        x[mark,1]+=amp*np.sin((i[mark]-n//4-1)*np.pi/(n//4))*np.cos(i[mark]/3)
    elif kind!='circle':x[:,1]+=amp*np.cos(i/(20 if kind=='wavy' else 5))
    return x

def design(n,scheme,eps):
    a,b=rows(n,scheme)
    if scheme=='cubic':
        a=a[1:-1];b=b[1:3]
    # Center a on a periodic 99-point grid, invert and use centered real coefficients.
    pad=(99-len(a))//2
    gamma=np.fft.fftshift(np.fft.ifft(1/np.fft.fft(np.fft.ifftshift(np.pad(a,pad)))).real)
    gamma=(gamma+gamma[::-1])/2
    gamma[np.abs(gamma)<=eps]=0.
    gamma=np.trim_zeros(gamma); gamma/=gamma.sum()
    return a,b,gamma

def plan(n,j,s,eps):
    if s!='trigonometric':return [design(n,s,eps)]*j
    return [design(n//2**i,s,eps) for i in range(j)]

def conv(x,w,mode):
    return correlate1d(x,w,axis=0,mode=mode,origin=(len(w)%2)-1)

def expand(x,a,b,mode='wrap'):
    y=np.empty((len(x)*2,2))
    y[::2]=conv(x,a,mode)
    y[1::2]=conv(x,b,mode)
    return y

def analyze(x,filters,mode='wrap'):
    ds=[]
    for a,b,g in filters:
        y=conv(x[::2],g,mode)
        ds.append(x-expand(y,a,b,mode))
        x=y
    return x,ds

def replay(c,ds,filters,odd_only):
    for d,(a,b,g) in zip(ds[::-1],filters[::-1]):
        c=expand(c,a,b)
        if odd_only:c[1::2]+=d[1::2]
        else:c+=d
    return c

def vmax(x):return np.linalg.norm(x,axis=-1).max()

def padded():
    # Independent implementation of padding and cropping for the published inputs.
    out=[]
    for kind,amp in [('circle',0),('wavy',.3),('base',.1),('base',.3),('quarter',.3)]:
        x=points(256,kind,amp)
        _,ds=analyze(np.tile(x,(5,1)),plan(256,4,'trigonometric',1e-15),'constant')
        for l,d in enumerate(ds[::-1],1):
            n=16*2**l
            keep=d[2*n:3*n]
            if kind!='quarter':keep=keep[11:-11]
            out.append((kind,amp,l,n,len(keep),vmax(keep),np.linalg.norm(keep,axis=1).mean()))
    save('legacy_geometry.csv','input amplitude level N retained_sites max_detail mean_detail',out)
    print('Figure 7 maxima',[row[-2] for row in out[-4:]])
    assert np.max(np.abs(np.array([r[-2] for r in out[-4:]])/np.array([.5683,.1681,.0138,.0020481])-1))<.003

def truncation():
    x=points();results=[]
    for s in METHODS:
        refc,d=pyramid(x,s,4)
        for eps in [1e-4,1e-8,1e-12,1e-15]:
            f=plan(256,4,s,eps)
            c,ds=analyze(x,f)
            residual=[]
            for a,b,g in f:
                h=np.convolve(a,g);h[len(h)//2]-=1
                residual.append(np.abs(h).sum())
            err=vmax(x-replay(c,ds,f,True))
            allerr=vmax(x-replay(c,ds,f,False))
            ev=max(vmax(detail[::2]) for detail in ds)
            diff=max(vmax(r-d[4-i]) for i,r in enumerate(ds))
            if eps==1e-15: assert max(diff,vmax(refc-c))<2e-13
            assert allerr<1e-14
            results.append([s,eps,*(len(z[-1]) for z in f),max(residual),ev,err,allerr,diff])
    save('truncation.csv','method epsilon taps256 taps128 taps64 taps32 max_r max_even max_error_odd_only max_error_all max_detail_change_vs_Fourier',results)
    for r in results[:4]:print(r[:6],['%.4g'%v for v in r[6:]])

def share(d):
    e=(d*d).sum(-1)
    n=e.shape[-1]
    return e[...,n//4:n//2].sum(-1)/e.sum(-1)

def radial_ls(x):
    # Fit x^2+y^2=2 a x+2 b y+c then use signed radial deviations.
    A=np.concatenate([2*x,np.ones_like(x[...,:1])],axis=-1)
    rhs=(x*x).sum(axis=-1)
    sol=np.stack([np.linalg.lstsq(a,y,rcond=None)[0] for a,y in zip(A,rhs)])
    z=sol[:,:2];R=np.sqrt(sol[:,2]+np.sum(z*z,axis=1))
    return (np.linalg.norm(x-z[:,None,:],axis=-1)-R[:,None])[...,None]

def localize():
    x=points()
    results=[]
    rng=np.random.default_rng(4032)
    noise=rng.standard_normal((500,256,2))
    for sd in (0,1e-4,1e-3):
        data=x[None]+sd*(noise if sd else noise[:1])
        for s in (*METHODS,'LS_radial'):
            if s=='LS_radial':d={4:radial_ls(data)}
            else:_,d=pyramid(data,s,4)
            for l in sorted(d):
                val=share(d[l])
                results.append([s,sd,len(data),l if s!='LS_radial' else '',d[l].shape[-2],val.mean(),val.std(ddof=1) if sd else '',np.quantile(val,.05),np.quantile(val,.95)])
                if l==4:print(s,sd,'%.5f'%val.mean())
    save('localization.csv','method sigma replications level N mean_energy_share sample_sd p05 p95',results)

def benchmark():
    out=[]
    tasks=[]
    for n,j in [(256,4),(1024,4),(1024,6),(4096,8),(16384,10)]:
        x=points(n,'circle')
        for s in METHODS:
            for eps in [1e-4,1e-8,1e-15]:
                f=plan(n,j,s,eps)
                tasks.append((n,j,s,eps,x,f))
    def elapsed(fn,r):
        start=time.process_time_ns()
        for _ in range(r):fn()
        return (time.process_time_ns()-start)*1e-3/r
    rng=np.random.default_rng(4032)
    for idx in rng.permutation(len(tasks)):
        n,j,s,eps,x,f=tasks[idx]
        build=lambda:plan(n,j,s,eps)
        run=lambda:analyze(x,f)
        build();run()
        st=[elapsed(build,10) for _ in range(9)]
        tm=[elapsed(run,10) for _ in range(9)]
        ks=[len(g) for _,_,g in f]
        out.append([n,j,s,eps,min(ks),max(ks),*np.percentile(st,[50,25,75]),*np.percentile(tm,[50,25,75])])
    save('cpu.csv','N J method eps shortest longest setup_us setup_q25 setup_q75 analysis_us analysis_q25 analysis_q75',sorted(out))
    cpu=next((l.strip() for l in Path('/proc/cpuinfo').read_text().splitlines() if 'model name' in l),'') if Path('/proc/cpuinfo').exists() else platform.processor()
    (HERE/'environment.txt').write_text('\n'.join((platform.platform(),cpu,'Python '+platform.python_version(),'NumPy '+np.__version__,'SciPy '+scipy.__version__))+'\n')

if __name__=='__main__':
    padded();truncation();localize();benchmark()
