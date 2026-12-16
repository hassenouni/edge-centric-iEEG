import unittest
import numpy as np,pandas as pd
from scipy import stats
from src.preprocessing import preprocess,windows,artifact_mask
from src.connectivity import adjacency,mean_connectivity
from src.nodal import eigenvector,entropy_series
from src.hcs import identify,aggregate
from src.edge_centrality import metrics,top_edges
from src.anatomy import uniform_soz,soz_fraction,module_summary,permutation_test,soz_interaction
from src.statistics import paired_summary,holm,residualize
from src.classification import lopo

class TestPipeline(unittest.TestCase):
    def test_preprocessing(self):
        rng=np.random.default_rng(4);x=rng.normal(size=(1024,4));z=preprocess(x,256,512,{'type':'none'})
        self.assertEqual(z.shape,(2048,4));w,t,n=windows(z,512,.6,-4)
        self.assertEqual(n,307);self.assertTrue(np.all(np.diff(t)>0));self.assertEqual(len(artifact_mask(w)),len(w))
    def test_connectivity(self):
        a=adjacency(np.column_stack((np.arange(20),-np.arange(20),np.sin(np.arange(20)))))
        np.testing.assert_allclose(a,a.T);np.testing.assert_allclose(np.diag(a),0);self.assertAlmostEqual(a[0,1],1)
        self.assertTrue(0<=mean_connectivity(a)<=1);v=eigenvector(a);self.assertAlmostEqual(np.linalg.norm(v),1)
    def test_entropy(self):
        rng=np.random.default_rng(2);v=rng.normal(size=(50,4));t=np.arange(50)*.6
        tt,z=entropy_series(v,t,20,5,expected_step=.6);self.assertEqual(len(z),7);self.assertTrue(np.isfinite(z).all())
        v[10]=np.nan;_,z2=entropy_series(v,t,20,5,expected_step=.6);self.assertLess(len(z2),len(z))
    def test_hcs(self):
        rng=np.random.default_rng(5);v=np.r_[rng.normal(-2,.1,(40,3)),rng.normal(2,.1,(40,3))];strength=np.r_[np.ones(40)*.1,np.ones(40)*.6]
        labels,h,info=identify(v,strength,np.ones(80,bool),[2,3,4],2,n_init=3)
        self.assertTrue(np.mean(labels[40:]==h)>.9);self.assertTrue(np.mean(labels[:40]==h)<.1)
        np.testing.assert_allclose(aggregate(np.arange(10)*60,np.arange(10),0,600),[2,7])
    def test_edges(self):
        a=np.array([[0,1,0],[1,0,1],[0,1,0]],float);pairs,m=metrics(a)
        np.testing.assert_allclose(m['BT'],[2/3,2/3])
        np.testing.assert_allclose(m['EV'],[2**-.5,2**-.5])
        self.assertEqual(top_edges(pairs,m['CL'],1).size,1)
        with self.assertRaises(ValueError):top_edges(pairs,m['CL'],3)
    def test_edge_ties(self):
        a=np.ones((4,4))-np.eye(4);p,m=metrics(a)
        np.testing.assert_allclose(m['BT'],np.ones(6)/6);np.testing.assert_allclose(m['EV'],np.ones(6)/np.sqrt(6))
        a=np.zeros((4,4))
        for i,j in [(0,1),(0,2),(1,3),(2,3)]:a[i,j]=a[j,i]=1
        _,m=metrics(a);np.testing.assert_allclose(m['BT'],np.ones(4)/3)
    def test_anatomy(self):
        h=np.zeros((4,4));n=h.copy();h[0,2]=4;n[2,3]=4;s=np.array([1,1,0,0],bool)
        self.assertAlmostEqual(uniform_soz(4,2),5/6);self.assertEqual(soz_fraction(h,s),1)
        self.assertEqual(module_summary(h,['F','F','N','O'])['cross'],1)
        obs,null,p=permutation_test([(s,h,n)],30,1);self.assertEqual(obs,1);self.assertEqual(len(null),30);self.assertTrue(0<p<=1)
        v=np.array([[2,2,1,1],[1,1,1,1]]);self.assertEqual(soz_interaction(v,np.array([1,0]),1,s,np.ones(2,bool)),1)
    def test_statistics(self):
        d=[1,2,3,4];a=paired_summary(d);self.assertAlmostEqual(a['p'],stats.ttest_1samp(d,0).pvalue);self.assertTrue(a['dz_ci_low']<a['dz']<a['dz_ci_high'])
        np.testing.assert_allclose(holm([.01,.04,.02]),[.03,.04,.04]);np.testing.assert_allclose(residualize(np.array([1,3,5]),np.arange(3)),0,atol=1e-12)
    def test_classification(self):
        rng=np.random.default_rng(10);rows=[]
        for p in range(5):
            for label in range(2):
                features={k:rng.normal()+label for k in ['hcs','entropy','mean_connectivity','NN','EV','CL','BT']}
                rows.append({'patient':str(p),'label':label,**features})
        pred,table,roc=lopo(pd.DataFrame(rows),2,bootstrap=10)
        self.assertEqual(pred.shape,(10,9));self.assertEqual(len(table),7);self.assertTrue(table.auc.between(0,1).all());self.assertTrue(np.isfinite(pred.iloc[:,2:]).all().all())
if __name__=='__main__':unittest.main()
