import numpy as np
import pandas as pd
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,roc_curve

FEATURES={'M0':['mean_connectivity'],'M1':['hcs','entropy'],'M2':['hcs','entropy','mean_connectivity'],'M3':['NN','EV','CL','BT'],'M4':['hcs','entropy','mean_connectivity','NN','EV'],'M5':['hcs','entropy','mean_connectivity','CL','BT'],'M6':['hcs','entropy','mean_connectivity','NN','EV','CL','BT']}
def lopo(df,seed,C=1,max_iter=1000,bootstrap=1000):
    df=df.reset_index(drop=True);ids=df.patient.unique()
    if len(ids)<3 or not all(sorted(z.label)==[0,1] for _,z in df.groupby('patient')):raise ValueError('Require one matched control/preictal pair per patient')
    pred=df[['patient','label']].copy()
    for model,cols in FEATURES.items():
        pred[model]=np.nan
        for p in ids:
            te=df.patient==p;tr=~te
            clf=make_pipeline(StandardScaler(),LogisticRegression(C=C,max_iter=max_iter,random_state=seed))
            clf.fit(df.loc[tr,cols],df.loc[tr,'label']);pred.loc[te,model]=clf.predict_proba(df.loc[te,cols])[:,1]
    auc={m:roc_auc_score(pred.label,pred[m]) for m in FEATURES};rng=np.random.default_rng(seed)
    indices={p:np.flatnonzero(pred.patient==p) for p in ids};boot={m:[] for m in FEATURES}
    for _ in range(bootstrap):
        ix=np.concatenate([indices[p] for p in rng.choice(ids,len(ids),replace=True)]);b=pred.iloc[ix];base=roc_auc_score(b.label,b.M2)
        for m in FEATURES:boot[m].append(roc_auc_score(b.label,b[m])-base)
    table=pd.DataFrame([{'model':m,'auc':auc[m],'gain_vs_M2':auc[m]-auc['M2'],'ci_low':np.quantile(boot[m],.025),'ci_high':np.quantile(boot[m],.975)} for m in FEATURES])
    rocs=[]
    for m in FEATURES:
        fpr,tpr,threshold=roc_curve(pred.label,pred[m]);rocs.extend({'model':m,'fpr':a,'tpr':b,'threshold':c} for a,b,c in zip(fpr,tpr,threshold))
    return pred,table,pd.DataFrame(rocs)
