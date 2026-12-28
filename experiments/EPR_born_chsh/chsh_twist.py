# Flânerie EPR : CHSH comme cycle frustré. Signes (±1) contre vecteurs unité (relaxation).
import numpy as np, itertools, json
rng=np.random.default_rng(20261227)
def classical(w,sgn):   # max sur a0,a1,b0,b1 = ±1 de sum w_e s_e a_x b_y
    E=[(0,0),(0,1),(1,0),(1,1)]
    return max(sum(w[k]*sgn[k]*a[x]*b[y] for k,(x,y) in enumerate(E)) for a in itertools.product([1,-1],repeat=2) for b in itertools.product([1,-1],repeat=2))
def vector(w,sgn,d=4,restarts=60,iters=4000):
    E=[(0,0),(0,1),(1,0),(1,1)]; best=-1e9
    for _ in range(restarts):
        A=rng.normal(size=(2,d)); B=rng.normal(size=(2,d))
        for _ in range(iters):   # montée alternée exacte : chaque vecteur s'aligne sur son champ
            for x in range(2):
                h=sum(w[k]*sgn[k]*B[y] for k,(xx,y) in enumerate(E) if xx==x); A[x]=h/np.linalg.norm(h)
            for y in range(2):
                h=sum(w[k]*sgn[k]*A[x] for k,(x,yy) in enumerate(E) if yy==y); B[y]=h/np.linalg.norm(h)
        v=sum(w[k]*sgn[k]*A[x]@B[y] for k,(x,y) in enumerate(E)); best=max(best,v)
    return best
sg=[1,1,1,-1]
out={'CHSH':{'signes':classical([1]*4,sg),'vecteurs':vector([1]*4,sg),'2sqrt2':2*2**.5}}
tab=[]
for w in [0.1,0.2,0.3,1/3,0.34,0.4,0.5,0.7,1.0]:
    ws=[1,1,1,w]; c=classical(ws,sg); v=vector(ws,sg,restarts=20,iters=3000)
    s2=max(0,(3-1/w)/4); th=np.arcsin(s2**.5); plan=3*np.cos(th)-w*np.cos(3*th)
    tab.append({'w':round(w,4),'signes':c,'vecteurs_dim4':round(v,6),'famille_plane':round(float(plan),6),'avantage':round(v-c,6)})
out['lien_faible']=tab
ch=[]
for n in [2,3,4,6,10,50]:
    q=2*n*np.cos(np.pi/(2*n)); ch.append({'n':n,'signes':2*n-2,'vecteurs':round(q,5),'deficit_signes':round(1/n,5),'deficit_vecteurs':round(1-np.cos(np.pi/(2*n)),6)})
out['chaine']=ch
json.dump(out,open('RESULT_chsh_twist.json','w'),indent=1); print(json.dumps(out,indent=1))
