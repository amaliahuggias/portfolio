# Requires datos_culturales.xlsx and pandas, openpyxl, scipy, scikit-learn, numpy
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, cophenet
from scipy.spatial.distance import pdist, squareform
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score
raw = pd.read_excel("datos_culturales.xlsx")
X = raw.iloc[:, 1:].apply(pd.to_numeric).to_numpy()
Z = StandardScaler().fit_transform(X)
models = {k: KMeans(n_clusters=k, n_init=50, random_state=2026).fit(Z) for k in range(2,6)}
metrics = {k: silhouette_score(Z, m.labels_) for k,m in models.items()}
k = max(metrics, key=metrics.get)
m = models[k]
for j, model in models.items(): print(j, metrics[j], 1-model.inertia_/np.sum(Z**2))
order = np.argsort([X[m.labels_==i,8].mean() for i in range(k)])[::-1]
label = np.array([{old:i+1 for i,old in enumerate(order)}[x] for x in m.labels_])
for j in range(1,k+1): print(j, raw.iloc[label==j,0].tolist(), X[label==j].mean(0))
D = pdist(Z); W = linkage(Z, method="ward")
print("ARI Ward", adjusted_rand_score(label, fcluster(W,k,criterion="maxclust")))
print("ARI unscaled", adjusted_rand_score(label,KMeans(n_clusters=k,n_init=50,random_state=2026).fit_predict(X)))
for method in ["ward","average","complete"]: print(method,cophenet(linkage(Z,method=method),D)[0])
H=np.eye(len(Z))-np.ones((len(Z),len(Z)))/len(Z)
e,V=np.linalg.eigh(-0.5*H@(squareform(D)**2)@H)
print("MDS fit", e[-2:].sum()/e[e>1e-10].sum())

# Additional non-metric MDS (scikit-learn 1.8 API)
from sklearn.manifold import MDS
from scipy.stats import spearmanr
nmds = MDS(n_components=2, metric_mds=False, metric="precomputed", n_init=20, init="random", max_iter=1000, eps=1e-8, random_state=2026, normalized_stress=True)
xy = nmds.fit_transform(squareform(D))
print("Normalized stress", nmds.stress_)
print("Distance rank correlation", spearmanr(D,pdist(xy)).statistic)
