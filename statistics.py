import numpy as np
from scipy import stats,optimize

def paired_summary(d):
    d=np.asarray(d,float);d=d[np.isfinite(d)];n=len(d)
    if n<2 or d.std(ddof=1)==0:raise ValueError('Insufficient variable contrasts')
    m=d.mean();sd=d.std(ddof=1);t=m/(sd/np.sqrt(n));half=stats.t.ppf(.975,n-1)*sd/np.sqrt(n)
    # Invert noncentral t CDF for standardized effect interval.
    f=lambda a:optimize.brentq(lambda nc:stats.nct.cdf(t,n-1,nc)-a,-1e4,1e4)/np.sqrt(n)
    return {'n':n,'mean':m,'sd':sd,'ci_low':m-half,'ci_high':m+half,'t':t,'p':2*stats.t.sf(abs(t),n-1),'dz':m/sd,'dz_ci_low':f(.975),'dz_ci_high':f(.025)}

def holm(p):
    p=np.asarray(p);i=np.argsort(p);out=np.empty(len(p));out[i]=np.minimum(1,np.maximum.accumulate(p[i]*(len(p)-np.arange(len(p)))));return out

def residualize(y,x):
    design=np.column_stack((np.ones(len(x)),x));return y-design@np.linalg.lstsq(design,y,rcond=None)[0]
