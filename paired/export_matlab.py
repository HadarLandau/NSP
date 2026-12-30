"""Export parameters without requiring Python on the MATLAB machine."""
from train import unpack, HERE, predict, np
from scipy.io import savemat,loadmat
d=np.load(HERE/'model.npz')
w=list(unpack(d['w']))
out=HERE/'paired_model.mat'
savemat(out,dict(centers=d['centers'], W1=w[0], W2=w[1], W3=w[2], W4=w[3]),do_compression=True)
check=loadmat(out)
assert np.array_equal(check['centers'],d['centers'])
z=(check['centers']-5)/5
for n in range(1,5):
    W=check['W'+str(n)]
    z=z@W[:-1]+W[-1]
    if n<4:
        z=np.tanh(z)
assert np.max(abs((5+5*z).reshape(-1,128,2)-predict(d['w'],d['centers'])))<1e-12
