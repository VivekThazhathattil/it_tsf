"""Fig: extrapolation of linear model vs tree-based models and kNN."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from sklearn.tree import DecisionTreeRegressor as T; from sklearn.ensemble import RandomForestRegressor as RF, GradientBoostingRegressor as GB; from sklearn.neighbors import KNeighborsRegressor as KN; from sklearn.linear_model import LinearRegression as LR
rng = np.random.default_rng(0); x = np.sort(rng.uniform(0, 1, 100)); y = 2*x+0.1*rng.normal(size=100); xq = np.linspace(0, 2, 300)[:, None]
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(x, y, 'ko', ms=2.5, label='training data'); ax.plot(xq, 2*xq, 'k:', label='truth $2x$')
for m, c, ls, n in [(LR(), 'g', '-', 'linear'), (RF(200, random_state=0), 'r', '--', 'random forest'), (GB(random_state=0), 'b', '-.', 'gradient boosting'), (KN(5), 'm', (0, (1, 1)), '$5$-NN')]:
    ax.plot(xq, m.fit(x[:, None], y).predict(xq), c=c, ls=ls, label=n)
ax.axvline(1, color='c', lw=0.8); ax.set_xlabel('$x$'); ax.set_ylabel('prediction'); ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch33_ml_extrap', params=dict(n=100, noise=0.1))
