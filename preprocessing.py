import numpy as np
from scipy import signal
from fractions import Fraction

def preprocess(x, fs, target, filter_spec, montage='monopolar', pairs=None):
    x=np.asarray(x,dtype=float)
    if x.ndim!=2 or not np.isfinite(x).all() or fs<=0: raise ValueError('Expected finite samples × retained contacts and positive sampling rate')
    if not isinstance(filter_spec,dict) or 'type' not in filter_spec: raise ValueError('Specify recording-specific filter (including explicit none)')
    r=Fraction(float(target)/float(fs)).limit_denominator(100000)
    if r.numerator!=r.denominator:x=signal.resample_poly(x,r.numerator,r.denominator,axis=0)
    x=signal.detrend(x,axis=0)
    kind=filter_spec['type']
    if kind!='none':
        sos=signal.butter(int(filter_spec['order']),filter_spec['cutoff_hz'],btype=kind,fs=target,output='sos')
        x=signal.sosfiltfilt(sos,x,axis=0)
    if montage=='car': x=x-x.mean(axis=1,keepdims=True)
    elif montage=='bipolar':
        if pairs is None:raise ValueError('Bipolar contact pair mapping is required')
        x=x[:,pairs[:,0]]-x[:,pairs[:,1]]
    elif montage!='monopolar':raise ValueError(montage)
    return x

def windows(x, fs, seconds, start_s):
    # 0.6*512=307.2: rounding is a provisional choice, not an established author implementation.
    n=int(round(fs*seconds))
    if n<3:raise ValueError('Window too short')
    w=x[:len(x)//n*n].reshape(-1,n,x.shape[1])
    time=start_s+(np.arange(len(w))*n+n/2)/fs
    return w,time,n

def artifact_mask(w, frac=.05, sd=3, baseline=None):
    v=w.var(axis=1,ddof=1)
    b=v if baseline is None else v[baseline]
    if len(b)<2:raise ValueError('Insufficient artifact baseline')
    threshold=b.mean(axis=0)+sd*b.std(axis=0,ddof=1)
    return ((v>threshold).mean(axis=1)<=frac)&(v>0).all(axis=1)
