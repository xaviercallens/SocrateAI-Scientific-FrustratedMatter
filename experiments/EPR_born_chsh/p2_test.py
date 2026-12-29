# P2 : critère « résistances en série » sur cycles frustrés pondérés. Étage X (flottants), vectorisé.
# (Première version, boucles Python pures : arrêtée après 10 min sans résultat — trop lente, rien n'en a été lu.)
import numpy as np, json
rng=np.random.default_rng(20261227)
def ascent(W,d=4,R=6,iters=3000):
    N,m=W.shape; k=W.argmin(1); S=np.ones((N,m)); S[np.arange(N),k]=-1; C=(W*S)[:,None,:,None]   # (N,1,m,1)
    V=rng.normal(size=(N,R,m,d)); V/=np.linalg.norm(V,axis=-1,keepdims=True)
    for _ in range(iters):
        for i in range(m):
            h=C[:,:,i]*V[:,:,(i+1)%m]+C[:,:,i-1]*V[:,:,i-1]
            n=np.linalg.norm(h,axis=-1,keepdims=True); V[:,:,i]=np.where(n>0,h/np.maximum(n,1e-300),V[:,:,i])
    val=sum((W*S)[:,None,i]*np.einsum('nrd,nrd->nr',V[:,:,i],V[:,:,(i+1)%m]) for i in range(m))
    return val.max(1)
def planar(W,G=4001):
    N,m=W.shape; out=np.empty(N)
    for n in range(N):
        w=np.sort(W[n]); wk=w[0]; o=w[1:]
        def F(lam):
            th=np.arcsin(np.clip(lam[:,None]/o[None,:],0,1)); return (o*np.cos(th)).sum(1)-wk*np.cos(th.sum(1))
        lo,hi=0.0,o.min()
        for _ in range(6):
            lam=np.linspace(lo,hi,G); f=F(lam); j=int(f.argmax()); lo,hi=lam[max(j-1,0)],lam[min(j+1,G-1)]
        out[n]=f.max()
    return out
def run(m,N):
    W=np.exp(rng.uniform(-2.5,0,size=(N,m))); wm=W.min(1); Rr=wm*((1/W).sum(1)-1/wm); sg=W.sum(1)-2*wm
    ga=ascent(W)-sg; gp=planar(W)-sg; gap=np.maximum(ga,gp)
    keep=np.abs(1-Rr)>=1e-3; pred=Rr>1; obs=gap>1e-7; bad=keep&(pred!=obs)
    return {'m':m,'tires':N,'testes':int(keep.sum()),'bande_exclue':int((~keep).sum()),'avantage_predit':int((pred&keep).sum()),
            'exceptions':int(bad.sum()),'exemples':[{'R':float(Rr[i]),'gap_ascension':float(ga[i]),'gap_plan':float(gp[i])} for i in np.where(bad)[0][:6]],
            'max_(ascension_dim4 - plan)':float((ga-gp).max()),'plus_petit_gap_predit_positif':float(gap[pred&keep].min()),
            'plus_grand_gap_predit_nul':float(gap[(~pred)&keep].max())}
out={'cycle4':run(4,2000),'cycle6':run(6,500)}
out['temoin_positif']={'n=2':float(ascent(np.ones((1,4)))[0]),'attendu_2':2*2**.5,'n=3':float(ascent(np.ones((1,6)))[0]),'attendu_3':6*np.cos(np.pi/6)}
ex=[]
for p,q in [(0.6,0.6),(0.7,0.7),(0.72,0.7),(0.75,0.7),(0.8,0.7),(0.9,0.6)]:
    W=np.array([[p*q,p*(1-q),(1-p)*q,(1-p)*(1-q)]]); sg=W.sum()-2*W.min()
    qv=2**.5*(q*q+(1-q)**2)**.5*(p*p+(1-p)**2)**.5
    ex.append({'p':p,'q':q,'pq':round(p*q,4),'avantage':float(max(ascent(W)[0],planar(W)[0])-sg),'LLP_region2_moins_classique':float(qv-sg)})
out['P3_biais_produit']=ex
json.dump(out,open('RESULT_P2.json','w'),indent=1); print(json.dumps(out,indent=1))
