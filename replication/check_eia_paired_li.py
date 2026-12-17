"""Post-holdout mechanism diagnostic: paired removal of LI using exact profiled MC-NNM."""
import json, csv, sys
from pathlib import Path
import numpy as np
from run_eia_independent_validation import read, svt, P, QF, A, B, OBS, S, FRACTIONS, COEF, op, dump

OBS5=OBS.copy(); OBS5[16:32,24:48]=False
S5=np.zeros_like(S); S5[:A[1],:]=True; S5[:,:B[1]]=True
assert S5.sum()==OBS5.sum()-48-72+1 and S5.sum()+16*24==S.sum()
IDX=((A[1],B[2]),(A[2],B[1]),(A[2],B[2]))
c22=1/np.sqrt(2*16*2*24)

def five(y, fracs, absolute=None):
    # Zero fill only after masking; the residual objective uses S5, never the hidden zeros.
    z=np.where(OBS5,y,0.)
    X=np.where(S5,P.T@z@QF,0.)
    anc=z[-16:,:24].mean()+z[:16,-24:].mean()-z[:16,:24].mean()
    full=np.where(S,P.T@np.where(OBS,y,0.)@QF,0.) if absolute is not None else None
    scale=op(X); pairs=[(f,f*scale) for f in fracs]
    if absolute is not None: pairs.append(("fixed_raw_lambda",absolute*op(full)))
    out={}; h=np.zeros_like(X); size=max(1.,np.linalg.norm(X)); worst=0.
    for key,lam in sorted(pairs,key=lambda x:-x[1]):
        v=h.copy(); t=1.
        for k in range(1,15001):
            hn=svt(v+np.where(S5,X-v,0.),lam)
            if k%20==0:
                err=np.linalg.norm(svt(hn+np.where(S5,X-hn,0.),lam)-hn)
                if err<1e-9*size: break
            tn=(1+np.sqrt(1+4*t*t))/2
            v=hn+(t-1)/tn*(hn-h); h=hn;t=tn
        else: raise RuntimeError("unconverged")
        h=hn;worst=max(worst,err/size)
        out[key]=anc+COEF@np.array([h[v] for v in IDX])+c22*h[A[1],B[1]]
    return out,worst

def identities():
    g=np.random.default_rng(309712)
    for _ in range(25):
        M=g.normal(size=(48,72)); M+=g.normal(size=(48,1))+g.normal(size=(1,72))
        H=P.T@M@QF; Z=np.where(S5,H,0.)
        W=P@Z@QF.T
        assert np.max(abs(W[~OBS5]))<1e-12
        assert np.max(abs(Z-np.where(S5,P.T@np.where(OBS5,M,0.)@QF,0.)))<1e-12
        a=M[-16:,:24].mean()+M[:16,-24:].mean()-M[:16,:24].mean()
        assert abs(a+COEF@np.array([H[v] for v in IDX])+c22*H[A[1],B[1]]-M[-16:,-24:].mean())<1e-12

def main(book, prior, out):
    identities()
    docs=Path(prior); out=Path(out); out.mkdir(exist_ok=False)
    cfg=json.loads((docs/"calibration.json").read_text()); ff=cfg["penalty_fraction"]
    with (docs/"scored_cases.csv").open() as f: old=list(csv.DictReader(f))
    raw=read(book); rng=np.random.default_rng(2026121401)
    perms=[rng.permutation(48) for _ in range(24)]
    def window(era,i):
        j=(era-2014)*12
        return raw[perms[i],j:j+72]
    cases=[window(2014,i) for i in range(24)]
    cal=[five(m,FRACTIONS)[0] for m in cases]
    err={f:np.mean([(p[f]-m[-16:,-24:].mean())**2 for m,p in zip(cases,cal)]) for f in FRACTIONS}
    fb=min(FRACTIONS,key=lambda f:(err[f],-f))
    dump(out/"calibration.csv",[dict(fraction=f,without_li_mse=err[f],paired=f==ff,recalibrated=f==fb) for f in FRACTIONS])
    U=cases[0]; d={fb,ff}
    fit0,_=five(U,d); fit1,_=five(np.where(OBS5,U,2e20),d)
    assert fit0==fit1
    records=[]
    for r in old:
        era,i=int(r["era"]),int(r["mask"]); y=window(era,i)
        ref=float(r["target"]); assert abs(y[-16:,-24:].mean()-ref)<2e-13
        pred,kkt=five(y,d,ff)
        records.append(dict(era=era,mask=i,target=ref,all_six=float(r["nnm"]),
            without_li_same_fraction=pred[ff],without_li_calibrated=pred[fb],
            without_li_same_lambda=pred["fixed_raw_lambda"],kkt=kkt))
    dump(out/"results.csv",records)
    res=[]
    for key in ("all","2016","2018","2020","2022","2024"):
        rs=[r for r in records if key=="all" or str(r["era"])==key]
        M=np.array([[r[k]-r["target"] for k in ("all_six","without_li_same_fraction","without_li_calibrated","without_li_same_lambda")] for r in rs])
        res.append(dict(era=key,n=len(rs),rmse6=np.sqrt(np.mean(M[:,0]**2)),rmse5_same_fraction=np.sqrt(np.mean(M[:,1]**2)),
            rmse5_calibrated=np.sqrt(np.mean(M[:,2]**2)),rmse5_same_lambda=np.sqrt(np.mean(M[:,3]**2)),
            mae6=np.mean(abs(M[:,0])),mae5=np.mean(abs(M[:,1])),win6=int(np.sum(abs(M[:,0])<abs(M[:,1]))),
            median_abs_shift=np.median(abs(M[:,0]-M[:,1])),kkt=max(r["kkt"] for r in rs)))
    dump(out/"summary.csv",res)
if __name__=="__main__": main(*sys.argv[1:])
