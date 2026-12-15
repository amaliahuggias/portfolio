"""Adapted from the original MSc coursework; requires its original CSV."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
path = Path(sys.argv[1] if len(sys.argv)>1 else 'women_track_records.csv')
raw = pd.read_csv(path)
print('Missing positions:', np.argwhere(raw.isna().to_numpy()))
data = raw.dropna().copy()
x = data[[f'X{i}' for i in range(1,8)]].apply(pd.to_numeric)
if (x.std()==0).any(): raise ValueError('Constant variable')
z = (x-x.mean())/x.std(ddof=1)
e,v = np.linalg.eigh(z.cov())
order = np.argsort(e)[::-1]; e,v = e[order],v[:,order]
scores = z.to_numpy() @ v
model = PCA().fit(z)
scores2 = model.transform(z)
signs = np.sign((scores*scores2).sum(axis=0))
np.testing.assert_allclose(e/e.sum(), model.explained_variance_ratio_)
np.testing.assert_allclose(scores, scores2*signs, atol=1e-8)
print('Complete rows:',len(data))
print(pd.DataFrame({'explained_pct':100*e/e.sum(),'cumulative_pct':100*np.cumsum(e)/e.sum()}))
print('Loadings (sign arbitrary):',v[:,:2])
fig,ax=plt.subplots(figsize=(11,7))
ax.scatter(scores[:,0],scores[:,1])
for i,country in enumerate(data['COUNTRY']): ax.annotate(country,scores[i,:2],fontsize=7)
ax.set(xlabel='PC1',ylabel='PC2',title='PCA: country profiles')
ax.axhline(0,color='grey',lw=.6); ax.axvline(0,color='grey',lw=.6)
fig.tight_layout(); fig.savefig('pca-reproduced.png',dpi=150)
