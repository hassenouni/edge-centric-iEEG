import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import LinearOperator,eigsh

METRICS=('NN','EV','CL','BT')
def metrics(a):
    n=len(a);i,j=np.where(np.triu(a>0,1));w=a[i,j];e=len(w)
    if e==0:raise ValueError('No eligible edges')
    s=a.sum(axis=1)
    # Candidate formula; numerator and denominator convention need author verification.
    nn=w*(s[i]+s[j]-2*w)/(1+np.abs(s[i]-s[j]))
    # Incidence operator: mean weight between distinct edges that share a node.
    B=csr_matrix((np.ones(2*e),(np.r_[i,j],np.tile(np.arange(e),2))),shape=(n,e))
    def mv(x):return .5*(w*(B.T@(B@x))+(B.T@(B@(w*x))))-2*w*x
    if e==1:ev=np.ones(1)
    else:
        _,vec=eigsh(LinearOperator((e,e),matvec=mv,dtype=float),k=1,which='LA',v0=np.ones(e));ev=np.abs(vec[:,0]);ev/=np.linalg.norm(ev)
    lengths=np.zeros_like(a);lengths[a>0]=1/a[a>0]
    dist=dijkstra(csr_matrix(lengths),directed=False)
    if not np.isfinite(dist).all():raise ValueError('Disconnected network: author must specify convention')
    # Candidate: distance from a node to edge midpoint through the nearer endpoint.
    cl=n/(np.minimum(dist[:,i],dist[:,j])+w**-1/2).sum(axis=0)
    # Weighted shortest-path Brandes, counting tied paths and dividing ordered sum by n*(n-1).
    bt=np.zeros(e);idx=np.full((n,n),-1,int);idx[i,j]=idx[j,i]=np.arange(e)
    neighbors=[np.flatnonzero(a[k]>0) for k in range(n)]
    for source in range(n):
        order=np.argsort(dist[source]);sigma=np.zeros(n);sigma[source]=1.;pred=[[] for _ in range(n)]
        for u in order:
            for v in neighbors[u]:
                if dist[source,v]>dist[source,u] and np.isclose(dist[source,u]+lengths[u,v],dist[source,v],rtol=1e-10,atol=1e-12):
                    sigma[v]+=sigma[u];pred[v].append(u)
        dep=np.zeros(n)
        for v in order[::-1]:
            for u in pred[v]:
                c=sigma[u]/sigma[v]*(1+dep[v]);bt[idx[u,v]]+=c;dep[u]+=c
    bt/=n*(n-1)
    return np.column_stack((i,j)),dict(zip(METRICS,(nn,ev,cl,bt)))

def top_edges(pairs,scores,k=None,fraction=None):
    if fraction is not None:k=int(np.ceil(len(scores)*fraction))
    if k is None or k<1 or k>len(scores):raise ValueError('Requested top-k exceeds eligible edges; confirm rule')
    order=np.lexsort((pairs[:,1],pairs[:,0],-scores))
    return order[:k]
