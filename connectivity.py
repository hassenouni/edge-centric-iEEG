import numpy as np

def adjacency(window):
    a=np.abs(np.corrcoef(window,rowvar=False))
    if not np.isfinite(a).all():raise ValueError('Undefined correlations')
    a=np.clip(a,0,1);np.fill_diagonal(a,0)
    return a

def mean_connectivity(a):
    return a[np.triu_indices_from(a,1)].mean()
