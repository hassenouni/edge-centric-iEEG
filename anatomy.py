import numpy as np

def soz_interaction(v,labels,h,soz,select):
    soz=np.asarray(soz,bool);a=select&(labels==h);b=select&(labels>=0)&(labels!=h)
    if not(a.any() and b.any() and soz.any() and (~soz).any()):raise ValueError('Missing state or SOZ group')
    return (v[a][:,soz].mean()-v[b][:,soz].mean())-(v[a][:,~soz].mean()-v[b][:,~soz].mean())

def uniform_soz(n,s):
    return 1-(n-s)*(n-s-1)/(n*(n-1))

def soz_fraction(counts,soz):
    i,j=np.triu_indices(len(soz),1);w=counts[i,j]
    return w[np.asarray(soz)[i]|np.asarray(soz)[j]].sum()/w.sum()

def module_summary(counts,modules):
    i,j=np.triu_indices(len(modules),1);modules=np.asarray(modules);w=counts[i,j];total=w.sum()
    if total<=0:raise ValueError('Empty edge set')
    out={k:0. for k in ['FF','FN','FO','NN','NO','OO']}
    for a,b,c in zip(modules[i],modules[j],w):out[''.join(sorted((a,b)))]+=c/total
    out['cross']=sum(out[k] for k in ['FN','FO','NO'])
    n=len(modules);p0=1-sum((modules==g).sum()*((modules==g).sum()-1) for g in 'FNO')/(n*(n-1))
    out['cross_uniform_expected']=p0;out['cross_enrichment']=out['cross']/p0 if p0 else np.nan
    return out

def permutation_test(patients,n_perm,seed):
    # patients: list of (SOZ mask, HCS edge count matrix, non-HCS matrix)
    rng=np.random.default_rng(seed);obs=np.mean([soz_fraction(h,s)-soz_fraction(n,s) for s,h,n in patients])
    null=np.empty(n_perm)
    for r in range(n_perm):
        dif=[]
        for s,h,n in patients:
            z=rng.permutation(s);dif.append(soz_fraction(h,z)-soz_fraction(n,z))
        null[r]=np.mean(dif)
    return obs,null,(1+np.count_nonzero(np.abs(null)>=abs(obs)))/(n_perm+1)
