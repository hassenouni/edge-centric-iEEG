import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from src.preprocessing import preprocess,windows,artifact_mask
from src.connectivity import adjacency,mean_connectivity
from src.nodal import eigenvector,entropy_series
from src.hcs import identify,interval_average
from src.edge_centrality import metrics,top_edges,METRICS
from src.anatomy import soz_interaction,soz_fraction,uniform_soz,module_summary,permutation_test
from src.statistics import paired_summary,holm,residualize
from src.classification import lopo

ROOT=Path(__file__).resolve().parent
def digest_file(path):
    with open(path,"rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def resolve(p):
    path=Path(p)
    return path if path.is_absolute() else ROOT/path

def load_record(row,cfg):
    required=['raw_npz','contact_csv','first_sample_relative_s','filter_spec_json']
    if any(pd.isna(row[k]) or not str(row[k]).strip() for k in required):raise ValueError(f'{row.patient}: complete manifest fields {required}')
    raw=np.load(resolve(row.raw_npz),allow_pickle=False)
    x=raw['signal'];fs=float(raw['sampling_hz']);names=raw['contact_names'].astype(str).tolist()
    contacts=pd.read_csv(resolve(row.contact_csv),keep_default_na=False)
    if not {'contact_name','retain','soz','module'}.issubset(contacts):raise ValueError('Invalid contact metadata schema')
    if contacts.contact_name.duplicated().any() or len(set(names))!=len(names):raise ValueError('Duplicate contact IDs')
    contacts=contacts[contacts.retain==1].copy()
    montage=cfg['montage'];pairs=None
    if montage=='bipolar':
        if pd.isna(row.bipolar_pairs_csv):raise ValueError('Bipolar pair CSV required')
        bp=pd.read_csv(resolve(row.bipolar_pairs_csv),keep_default_na=False)
        pairs=np.array([(names.index(a),names.index(b)) for a,b in zip(bp.contact_a,bp.contact_b)])
        contacts=bp.rename(columns={'pair_name':'contact_name'})
    else:x=x[:,[names.index(z) for z in contacts.contact_name]]
    x=preprocess(x,fs,cfg['sampling_hz'],json.loads(row.filter_spec_json),montage,pairs)
    return x,contacts,float(row.first_sample_relative_s)

def interval(t,r):
    lo,hi=np.array(r)*3600
    return (t>=lo)&(t<hi)

def process(row,cfg,past_only,out):
    x,contacts,start=load_record(row,cfg);fs=cfg['sampling_hz'];w,t,n_samp=windows(x,fs,cfg['window_seconds'],start)
    if start>cfg['control_hours'][0]*3600 or t.max()<cfg['preictal_hours'][1]*3600-n_samp/fs:raise ValueError(f'{row.patient}: incomplete primary recording interval')
    if past_only and (start>cfg['calibration_hours'][0]*3600 or t.max()<cfg['preictal_hours'][1]*3600-n_samp/fs):
        raise ValueError(f'{row.patient}: incomplete -56 to 0 h recording for past-only analysis')
    # Artifact baseline is full-recording, as described; not completely prospective.
    good=artifact_mask(w,cfg['artifact_channel_fraction'],cfg['artifact_sd'])
    v=np.full((len(w),w.shape[2]),np.nan);strength=np.full(len(w),np.nan)
    for i in np.flatnonzero(good):
        a=adjacency(w[i]);v[i]=eigenvector(a,cfg['node_normalization']);strength[i]=mean_connectivity(a)
    cal=interval(t,cfg['calibration_hours']) if past_only else np.ones(len(t),bool)
    labels,h,state_info=identify(v,strength,cal,cfg['cluster_candidates'],cfg['seed'],cfg['n_init'])
    et,ent=entropy_series(v,t,cfg['entropy_vectors'],cfg['entropy_step'],cfg['entropy_regularization'],n_samp/fs)
    occupancy=np.where(labels<0,np.nan,labels==h).astype(float)
    pre=interval(t,cfg['preictal_hours']);ctrl=interval(t,cfg['control_hours'])
    # Edge features computed on the two analyzed intervals. State contrasts use preictal only.
    values=np.full((len(t),4),np.nan);n=len(contacts);counts={key:{s:np.zeros((n,n),dtype=np.int64) for s in ['HCS','nonHCS']} for key in METRICS}
    for i in np.flatnonzero(good&(pre|ctrl)):
        pairs,sc=metrics(adjacency(w[i]))
        for k,key in enumerate(METRICS):
            idx=top_edges(pairs,sc[key],cfg['top_k'],cfg['top_fraction']);values[i,k]=sc[key][idx].mean()
            if pre[i]:
                p=pairs[idx];m=counts[key]['HCS' if labels[i]==h else 'nonHCS'];np.add.at(m,(p[:,0],p[:,1]),1)
    def avg(times,z,r,trim):
        lo,hi=np.array(r)*3600;return interval_average(times,z,lo,hi,cfg['bin_minutes'],trim)
    rows=[]
    for label,r in [(0,cfg['control_hours']),(1,cfg['preictal_hours'])]:
        rows.append(dict(patient=row.patient,label=label,hcs=avg(t,occupancy,r,0),entropy=avg(et,ent,r,cfg['trim_fraction_each_tail']),mean_connectivity=avg(t,strength,r,0),**{k:avg(t,values[:,i],r,0) for i,k in enumerate(METRICS)}))
    last_pre=[cfg['preictal_hours'][1]-2,cfg['preictal_hours'][1]];last_ctrl=[cfg['control_hours'][1]-2,cfg['control_hours'][1]]
    contrast={'patient':row.patient,'hcs_pp':100*(rows[1]['hcs']-rows[0]['hcs']),'entropy_8h':rows[1]['entropy']-rows[0]['entropy'],'entropy_2h':avg(et,ent,last_pre,cfg['trim_fraction_each_tail'])-avg(et,ent,last_ctrl,cfg['trim_fraction_each_tail'])}
    a=pre&good&(labels==h);b=pre&good&(labels!=h)
    if not a.any() or not b.any():raise ValueError(f'{row.patient}: no preictal HCS or non-HCS observations')
    effect=[]
    for k,key in enumerate(METRICS):
        sel=pre&good;y=values[sel,k];res=residualize(y,strength[sel]);effect.append({'patient':row.patient,'metric':key,'original':values[a,k].mean()-values[b,k].mean(),'residual':res[labels[sel]==h].mean()-res[labels[sel]!=h].mean()})
    sozdata=None;sozrows=[];interaction=None;modules=None
    if row.soz_inclusion=='Node + edge':
        if not set(contacts.soz.astype(str)).issubset({'0','1'}):raise ValueError(f'{row.patient}: complete binary SOZ annotations required')
        soz=contacts.soz.astype(int).to_numpy().astype(bool)
        interaction={'patient':row.patient,'interaction':soz_interaction(v,labels,h,soz,pre)}
        sozdata={}
        for key,m in counts.items():
            ph=soz_fraction(m['HCS'],soz);pn=soz_fraction(m['nonHCS'],soz);p0=uniform_soz(n,soz.sum())
            sozrows.append({'patient':row.patient,'metric':key,'HCS_pct':100*ph,'nonHCS_pct':100*pn,'delta_pp':100*(ph-pn),'uniform_expected':p0,'HCS_enrichment':ph/p0,'nonHCS_enrichment':pn/p0})
            sozdata[key]=(soz,m['HCS'],m['nonHCS'])
    if row.module_analysis=='yes':
        groups=contacts.module.to_numpy()
        if not set(groups).issubset(set('FNO')):raise ValueError(f'{row.patient}: complete F/N/O annotations required')
        modules={'patient':row.patient}
        for s,m in counts['CL'].items():modules.update({s+'_'+k:z for k,z in module_summary(m,groups).items()})
    # Counts for 15-min figure bins (not fit or interpolate plotted values).
    temporal=[]
    for label,r in [('Control',cfg['control_hours']),('Preictal',cfg['preictal_hours'])]:
        for a_s in np.arange(r[0]*3600,r[1]*3600,900):
            sel=(t>=a_s)&(t<a_s+900)&good
            se=(et>=a_s)&(et<a_s+900)
            temporal.append({'patient':row.patient,'condition':label,'bin_start_relative_s':a_s,'N_valid':sel.sum(),'N_HCS':np.sum(sel&(labels==h)),'HCS_pct':100*np.sum(sel&(labels==h))/sel.sum() if sel.any() else np.nan,'entropy':ent[se].mean() if se.any() else np.nan})
    pd.DataFrame(temporal).to_csv(out/f'{row.patient}_temporal.csv',index=False)
    pd.DataFrame({'contact_name':contacts.contact_name}).to_csv(out/f'{row.patient}_contact_order.csv',index=False)
    np.savez_compressed(out/f'{row.patient}_state_edge_counts.npz',**{key+'_'+s:z for key,m in counts.items() for s,z in m.items()})
    (out/f'{row.patient}_calibration.json').write_text(json.dumps({**state_info,'window_samples':n_samp,'valid_windows':int(good.sum()),'windows_total':len(w),'past_only':past_only},indent=2))
    return rows,contrast,effect,sozrows,sozdata,interaction,modules,temporal

def summarize(df,cols):
    a=pd.DataFrame([{'metric':k,**paired_summary(df[k])} for k in cols]);a['holm_p']=holm(a.p);return a

def main():
    pa=argparse.ArgumentParser(description=__doc__);pa.add_argument('--manifest',type=Path,default=ROOT/'config/data_manifest.csv');pa.add_argument('--config',type=Path,default=ROOT/'config/parameters.json');pa.add_argument('--out',type=Path,default=ROOT/'analysis_runs'/'reference');pa.add_argument('--past-only',action='store_true');pa.add_argument('--allow-unverified-methods',action='store_true');pa.add_argument('--validate-only',action='store_true');args=pa.parse_args()
    cfg=json.loads(args.config.read_text());data=pd.read_csv(args.manifest)
    supported={'window_sample_rounding':'nearest_integer','artifact_baseline':'full_recording','entropy_formula':'gaussian_differential_entropy','elbow_rule':'max_distance_to_chord','hcs_aggregation':'raw_fraction','nn_formula':'candidate_weight_strength_sum_over_imbalance','closeness_formula':'candidate_endpoint_min_distance_with_half_edge','edge_window_summary':'mean_top_k','residual_method':'within_patient_linear_regression','feature_scaling':'fold_standard_scaler'}
    for key,value in supported.items():
        if cfg.get(key)!=value:raise ValueError(f'Unimplemented method choice: {key}={cfg.get(key)}')
    if data.patient.duplicated().any():raise ValueError('Duplicate patient IDs')
    missing=[]
    for row in data.itertuples(index=False):
        for k in ['raw_npz','contact_csv','first_sample_relative_s','filter_spec_json']:
            val=getattr(row,k)
            if pd.isna(val) or not str(val).strip():missing.append(f'{row.patient}: {k}')
            elif k in ('raw_npz','contact_csv') and not resolve(val).is_file():missing.append(f'{row.patient}: {k} path not found')
    if args.past_only:
        excluded=data.loc[data.reported_pre_seizure_h<56,'patient'].tolist()
        if excluded:missing.append('Past-only requires >=56 h: '+', '.join(excluded)+' (define and document eligible subset before execution)')
    if args.validate_only:
        print(json.dumps({'method_author_confirmed':cfg['author_confirmed'],'missing_inputs':missing,'ready':not missing and cfg['author_confirmed']},indent=2));return
    if missing:raise ValueError('Missing input metadata/data:\n'+'\n'.join(missing))
    if not cfg['author_confirmed'] and not args.allow_unverified_methods:raise ValueError('Unverified method choices. See docs/METHOD_DECISIONS.md; explicit --allow-unverified-methods enables exploratory run only.')
    out=args.out
    if out.exists() and any(out.iterdir()):raise ValueError('Use a new empty output directory; preserve prior runs')
    out.mkdir(parents=True,exist_ok=True);(out/'run_provenance.json').write_text(json.dumps({'status':'author-confirmed configuration' if cfg['author_confirmed'] else 'UNVERIFIED INDEPENDENT IMPLEMENTATION','config':cfg,'past_only':args.past_only,'manifest_sha256':hashlib.sha256(args.manifest.read_bytes()).hexdigest(),'input_sha256':{r.patient:{k:digest_file(resolve(getattr(r,k))) for k in ['raw_npz','contact_csv']} for r in data.itertuples(index=False)}},indent=2))
    features=[];contrasts=[];effects=[];sozrows=[];perms={k:[] for k in METRICS};interactions=[];module=[];time=[]
    for _,row in data.iterrows():
        print('Processing',row.patient,flush=True)
        f,c,e,s,p,i,m,t=process(row,cfg,args.past_only,out);features+=f;contrasts.append(c);effects+=e;sozrows+=s;time+=t
        if p:
            for key,z in p.items():perms[key].append(z)
        if i:interactions.append(i)
        if m:module.append(m)
    frames={'features':pd.DataFrame(features),'contrasts':pd.DataFrame(contrasts),'edge_effects':pd.DataFrame(effects),'soz':pd.DataFrame(sozrows),'interactions':pd.DataFrame(interactions),'modules':pd.DataFrame(module),'temporal':pd.DataFrame(time)}
    results={'table2_stats':summarize(frames['contrasts'],['hcs_pp','entropy_8h','entropy_2h'])}
    vals=frames['contrasts'].hcs_pp;results['hcs_sign_test']=pd.DataFrame([{'positive':(vals>0).sum(),'negative':(vals<0).sum(),'p':binomtest(int((vals>0).sum()),int((vals!=0).sum()),.5).pvalue}])
    for col in ['original','residual']:
        q=pd.DataFrame([{'metric':key,**paired_summary(z[col])} for key,z in frames['edge_effects'].groupby('metric')]);q['holm_p']=holm(q.p);results['table5_'+col]=q
    if interactions:results['table3_stats']=pd.DataFrame([paired_summary(frames['interactions'].interaction)])
    if module:
        results['table4_raw_and_normalized']=pd.DataFrame([{'measure':k,**paired_summary(frames['modules']['HCS_'+k]-frames['modules']['nonHCS_'+k])} for k in ['cross','cross_enrichment']])
    if sozrows:
        q=pd.DataFrame([{'metric':key,**paired_summary(z.delta_pp)} for key,z in frames['soz'].groupby('metric')]);q['holm_p']=holm(q.p);results['table5_soz_stats']=q
        permstats=[];nulls={}
        for key,pats in perms.items():
            observed,null,p=permutation_test(pats,cfg['permutations'],cfg['seed']);permstats.append({'metric':key,'observed_difference':observed,'null_mean_difference':null.mean(),'p_two_sided':p});nulls[key]=null
        q=pd.DataFrame(permstats);q['holm_p']=holm(q.p_two_sided);results['permutation_stats']=q;results['permutation_raw']=pd.DataFrame(nulls)
    pred,auc,roc=lopo(frames['features'],cfg['seed'],cfg['logistic_C'],cfg['logistic_max_iter'],cfg['bootstrap_resamples']);results.update(lopo_predictions=pred,table6_auc=auc,roc_points=roc)
    with pd.ExcelWriter(out/'recomputed_results.xlsx') as writer:
        for name,df in {**frames,**results}.items():df.to_excel(writer,sheet_name=name[:31],index=False)
    print('Finished independent analysis; reconcile with manuscript before publication.')
if __name__=='__main__':main()
