from classical import B,H,IDS,OUT,matrix
from sklearn.decomposition import PCA
import numpy as np,pandas as pd
rows=[]
for kind in ['Biomarker','HRGC','Integrated']:
 X=matrix(kind); p=PCA(svd_solver='full').fit(X); s=p.transform(X); cols=list(B.columns) if kind=='Biomarker' else list(H.columns) if kind=='HRGC' else ['B:'+c for c in B]+['H:'+c for c in H]
 old=pd.read_csv(OUT/f'{kind}_pca_variance.csv').iloc[:,0].to_numpy(); err=np.max(abs(old-p.explained_variance_ratio_)); assert err<1e-10
 pd.DataFrame(p.components_.T,index=cols,columns=[f'PC{i+1}' for i in range(len(p.components_))]).to_csv(OUT/f'{kind}_eigenvectors_verified.csv')
 pd.DataFrame(s,index=IDS).to_csv(OUT/f'{kind}_all_scores_verified.csv')
 corr=np.corrcoef(X.T,s[:,:3].T)[:X.shape[1],X.shape[1]:];pd.DataFrame(corr,index=cols,columns=['PC1','PC2','PC3']).to_csv(OUT/f'{kind}_correlation_loadings_verified.csv')
 rows.append([kind,*p.explained_variance_ratio_[:3]*100,p.explained_variance_ratio_[:2].sum()*100,p.explained_variance_ratio_[:3].sum()*100,err])
pd.DataFrame(rows,columns=['input','PC1_pct','PC2_pct','PC3_pct','PC12_pct','PC123_pct','max_variance_difference']).to_csv(OUT/'pca_audit.csv',index=False)
a=pd.read_csv(OUT/'assignments.csv',index_col=0)['Biomarker_GMM_3']; groups={}
for k in a.unique():
 ids=a.index[a==k]; name='A' if 'S14' in ids else 'B' if 'S24' in ids else 'D' if 'S6' in ids else 'C';groups[name]=ids
med=pd.DataFrame({k:B.loc[v].median() for k,v in groups.items()});med.to_csv(OUT/'biomarker_group_medians_verified.csv')
eta=sum(len(v)*(B.loc[v].mean()-B.mean())**2 for v in groups.values())/((B-B.mean())**2).sum();eta.sort_values(ascending=False).to_csv(OUT/'biomarker_eta_verified.csv',header=['eta_squared'])
X=matrix('Biomarker');p=PCA(svd_solver='full').fit(X);z=pd.DataFrame(X,index=IDS,columns=B.columns);delta=z.loc[groups['D']].mean()-z.loc[groups['C']].mean();con=delta*p.components_[2]; out=pd.DataFrame({'PC3_eigenvector':p.components_[2],'standardized_mean_difference_D_C':delta,'score_difference_contribution':con,'absolute_contribution':abs(con)}).sort_values('absolute_contribution',ascending=False);out.to_csv(OUT/'PC3_group_contributions_verified.csv');assert np.isclose(con.sum(),p.transform(X)[[5,6],2].mean()-p.transform(X)[B.index.get_indexer(groups['C']),2].mean());print(pd.read_csv(OUT/'pca_audit.csv').to_string(index=False));print(eta.sort_values(ascending=False).head());print(out.head());print(med.loc[['Ts/(Ts+Tm)','Dia/(Dia+Reg)','C29/C30 hopane']])
