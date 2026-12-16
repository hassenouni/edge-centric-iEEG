import numpy as np
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from scipy.stats import trim_mean

def identify(v, strength, calibration, candidates, seed, n_init=100):
    valid=np.isfinite(v).all(axis=1)&np.isfinite(strength)
    fit=valid&calibration
    if fit.sum()<max(candidates):raise ValueError('Insufficient calibration windows')
    scaler=StandardScaler().fit(v[fit]);z=scaler.transform(v[valid]);zfit=scaler.transform(v[fit])
    models=[KMeans(n_clusters=k,random_state=seed,n_init=n_init,init='k-means++').fit(zfit) for k in candidates]
    inertia=np.array([m.inertia_ for m in models]);anchor=((zfit-zfit.mean(axis=0))**2).sum()
    xx=(np.asarray(candidates)-1)/(max(candidates)-1)
    if anchor<=inertia[-1]:raise ValueError('No cluster separation')
    norm=(inertia-inertia[-1])/(anchor-inertia[-1]);i=int(np.argmax(1-xx-norm))
    m=models[i];means=np.array([strength[fit][m.labels_==k].mean() for k in range(m.n_clusters)])
    if not np.isfinite(means).all():raise ValueError('Empty calibration cluster')
    h=int(np.argmax(means));labels=np.full(len(v),-1);labels[valid]=m.predict(z)
    return labels,h,{'k':m.n_clusters,'cluster_mean_connectivity':means.tolist(),'inertia':inertia.tolist(),'candidate_k':list(candidates)}

def aggregate(t,v,lo,hi,minutes=5,trim=.05):
    t=np.asarray(t);v=np.asarray(v);step=minutes*60
    edges=np.arange(lo,hi+step/2,step);values=[]
    for a,b in zip(edges[:-1],edges[1:]):
        z=v[(t>=a)&(t<b)];z=z[np.isfinite(z)]
        values.append(trim_mean(z,trim) if len(z) else np.nan)
    return np.array(values)

def interval_average(t,v,lo,hi,minutes=5,trim=.05):
    vals=aggregate(t,v,lo,hi,minutes,trim)
    if not np.isfinite(vals).all():raise ValueError(f'Missing complete summary bins: {lo} to {hi} seconds')
    return vals.mean()
