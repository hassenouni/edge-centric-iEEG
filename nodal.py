import numpy as np

def eigenvector(a, normalization='l2'):
    _,v=np.linalg.eigh(a);v=np.abs(v[:,-1])
    if normalization=='l1':return v/v.sum()
    if normalization=='l2':return v/np.linalg.norm(v)
    raise ValueError(normalization)

def entropy_series(v,t,block=300,step=25,epsilon=1e-6,expected_step=None):
    times=[];values=[]
    for i in range(0,len(v)-block+1,step):
        z=v[i:i+block];tt=t[i:i+block]
        # Do not quietly concatenate gaps caused by artifacts.
        if not np.isfinite(z).all():continue
        if expected_step is not None and not np.allclose(np.diff(tt),expected_step,rtol=1e-6,atol=1e-6):continue
        c=np.atleast_2d(np.cov(z,rowvar=False));n=c.shape[0];reg=epsilon*np.trace(c)
        if reg<=0:continue
        sign,logdet=np.linalg.slogdet(c+reg*np.eye(n))
        if sign<=0:continue
        values.append(.5*(n*np.log(2*np.pi*np.e)+logdet));times.append(tt.mean())
    return np.asarray(times),np.asarray(values)
