"""Proof of Pattern, Test 01: do pyramids line up more than chance?
Run: pip install numpy && python alignment_test.py  (reads sites.csv, writes results.json)
"""
import itertools, csv, json
import numpy as np
SITES = [(r["site"], float(r["latitude"]), float(r["longitude"]), r["region"]) for r in csv.DictReader(open("sites.csv"))]
R = 6371.0
rng = np.random.default_rng(2026)
names = [s[0] for s in SITES]
lat0 = np.array([s[1] for s in SITES]); lon0 = np.array([s[2] for s in SITES])
regions = [s[3] for s in SITES]; ureg = sorted(set(regions)); ridx = np.array([ureg.index(r) for r in regions])
N = len(SITES); T = np.array(list(itertools.combinations(range(N), 3)))
def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)
def offline(lat, lon, min_span=1000.0):
    X = xyz(lat, lon); D = R*np.arccos(np.clip(X @ X.T, -1, 1))
    i, j, k = T[:,0], T[:,1], T[:,2]
    lr = (D[i,j]>=min_span)&(D[i,k]>=min_span)&(D[j,k]>=min_span)
    best = np.full(len(T), np.inf)
    for a,b,c in ((i,j,k),(i,k,j),(j,k,i)):
        n = np.cross(X[a],X[b]); n/=np.linalg.norm(n,axis=1,keepdims=True)
        best = np.minimum(best, R*np.arcsin(np.abs(np.sum(n*X[c],axis=1))))
    best[~lr] = np.inf
    return best
def null_shift():
    dla = rng.uniform(-15,15,len(ureg)); dlo = rng.uniform(-30,30,len(ureg))
    return np.clip(lat0+dla[ridx],-80,80), lon0+dlo[ridx]
def null_scatter():
    return np.clip(lat0+rng.uniform(-10,10,N),-80,80), lon0+rng.uniform(-10,10,N)
ITER = 5000
tols = (25, 50, 100)
real_best = offline(lat0, lon0)
real = {t: int((real_best<=t).sum()) for t in tols}
out = {"n_sites": N, "n_triples": int(len(T)), "iter": ITER, "real": real}
for lab, fn in (("shift", null_shift), ("scatter", null_scatter)):
    sims = {t: [] for t in tols}; tight = []
    for _ in range(ITER):
        b = offline(*fn())
        for t in tols: sims[t].append(int((b<=t).sum()))
        tight.append(int((b<=1.0).sum()))
    out[lab] = {t: {"mean": float(np.mean(v)), "p5": float(np.percentile(v,5)), "p95": float(np.percentile(v,95)),
                    "p_ge_real": float((np.sum(np.array(v)>=real[t])+1)/(ITER+1))} for t,v in sims.items()}
    out[lab]["within_1km_mean"] = float(np.mean(tight))
out["real_within_1km"] = int((real_best<=1.0).sum())
# robustness: jitter real coordinates by ~3 km (sd) 300 times
jit = []
for _ in range(300):
    dl = rng.normal(0, 3/111, N); dg = rng.normal(0, 3/111, N)/np.cos(np.radians(lat0))
    jit.append(int((offline(lat0+dl, lon0+dg)<=25).sum()))
out["jitter25"] = {"mean": float(np.mean(jit)), "min": int(min(jit)), "max": int(max(jit))}
# the headline triple
idx = {n:i for i,n in enumerate(names)}
a,b,c = idx["Teotihuacan - Sun"], idx["Caral"], idx["Koh Ker - Prasat Thom"]
X = xyz(lat0, lon0)
n = np.cross(X[a],X[b]); n/=np.linalg.norm(n)
out["headline_offset_km"] = float(R*np.arcsin(abs(n@X[c])))
# same with UNESCO's Caral point
Xc = xyz(np.array([-(10+53/60+54/3600)]), np.array([-(77+31/60+32/3600)]))[0]
n2 = np.cross(X[a], Xc); n2/=np.linalg.norm(n2)
out["headline_offset_km_unesco_caral"] = float(R*np.arcsin(abs(n2@X[c])))
json.dump(out, open("results.json","w"), indent=1)
print(json.dumps(out, indent=1))
