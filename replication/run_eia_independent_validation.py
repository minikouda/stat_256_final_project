"""Locked independent EIA comparison; calibration, all predictions, then evaluation."""
from pathlib import Path
import csv, hashlib, json, sys
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from scipy.linalg import svd
from bridge_fit import fit
from check_unequal_staircase_geometry import project, config, op

R=(16,)*3; C=(24,)*3
ST="AL AZ AR CA CO CT DE FL GA ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY".split()
ST=sorted(ST); assert len(ST)==48
FRACTIONS=[.01,.03,.07,.15,.30,.60,1.]
Q="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def read(book):
    with zipfile.ZipFile(book) as z:
        ss=["".join(v.text or "" for v in el.iter(Q+"t")) for el in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        xml=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    out=np.full((48,192),np.nan)
    for row in xml.iter(Q+"row"):
        ix=int(row.get("r"))
        if ix<3: continue
        vals={}
        for c in row:
            v=c.find(Q+"v")
            if v is not None:
                vals[c.get("r").rstrip("0123456789")]=ss[int(v.text)] if c.get("t")=="s" else float(v.text)
        if ix==3:
            assert [vals[k] for k in ("A","B","C","F","G")]==["Year","Month","State","Megawatthours","Count"]
            continue
        if vals.get("C") not in ST or "A" not in vals or not 2010<=vals["A"]<=2025: continue
        i=ST.index(vals["C"]); j=(int(vals["A"])-2010)*12+int(vals["B"])-1
        assert np.isnan(out[i,j]) and vals["F"]>0 and vals["G"]>0
        out[i,j]=np.log(vals["F"]/vals["G"])
    assert np.isfinite(out).all()
    return out

P,QF,A,B,OBS,W,COEF=config(R,C)
S=np.zeros((47,71),bool)
for i in range(3):
  for j in range(3-i):
    S[A[i]:A[i+1],B[j]:B[j+1]]=True
assert S.sum()==OBS.sum()-48-72+1
def svt(X,lam):
    u,s,v=svd(X,full_matrices=False,check_finite=False,lapack_driver="gesdd")
    k=np.count_nonzero(s>lam)
    return (u[:,:k]*(s[:k]-lam))@v[:k]
def predict(Y,fracs):
    assert np.all(Y[~OBS]==0)
    tls=fit(Y,R,C)
    blocks,anchor=project(Y,R,C)
    rate=svd(blocks[1][1],compute_uv=False,check_finite=False)
    data=np.where(S,P.T@Y@QF,0.)
    mx=op(data); size=max(1.,np.linalg.norm(data))
    h=np.zeros_like(data)
    pred={}; worst=0.; maxit=0
    for f in sorted(fracs,reverse=True):
        lam=f*mx; y=h.copy(); t=1.
        for k in range(1,15001):
            h1=svt(y+np.where(S,data-y,0.),lam)
            if k%20==0:
                err=np.linalg.norm(svt(h1+np.where(S,data-h1,0.),lam)-h1)
                if err<=size*1e-9: break
            t1=(1+np.sqrt(1+4*t*t))/2
            y=h1+((t-1)/t1)*(h1-h)
            h=h1;t=t1
        else: raise RuntimeError("unconverged original MC-NNM")
        h=h1; worst=max(worst,err/size); maxit=max(maxit,k)
        y0=anchor+COEF@np.array([h[A[1],B[2]],h[A[2],B[1]],h[A[2],B[2]]])
        assert abs(y0-anchor)<=tls[2]+1e-6
        pred[f]=float(y0)
    return anchor,tls[1],tls[2],float(np.sum(rate[:2]**2)/np.sum(rate**2)),pred,worst,maxit
def dump(path,rows):
    with path.open("x",newline="") as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def main(book,out):
    out=Path(out); out.mkdir(exist_ok=False)
    raw=read(book)
    rng=np.random.default_rng(2026121401)
    perms=[rng.permutation(48) for _ in range(24)]
    def preds(era,fracs):
        start=(era-2014)*12
        return [predict(np.where(OBS,raw[ix,start:start+72],0.),fracs) for ix in perms]
    def truth(era,i):
        start=(era-2014)*12
        return raw[perms[i][-16:],start+48:start+72].mean()
    p=preds(2014,FRACTIONS); y=np.array([truth(2014,i) for i in range(24)])
    mse={f:float(np.mean([(a[4][f]-b)**2 for a,b in zip(p,y)])) for f in FRACTIONS}
    frac=min(FRACTIONS,key=lambda f:(mse[f],-f))
    rad=float(np.quantile(np.abs(np.array([z[1] for z in p])-y),.9,method="higher"))
    cutoff=float(np.median([z[3] for z in p]))
    (out/"calibration.json").write_text(json.dumps(dict(workbook_sha=hashlib.sha256(Path(book).read_bytes()).hexdigest(),shape=raw.shape,penalty_fraction=frac,calibration_mse=mse,radius=rad,li_calibration_median=cutoff),indent=2))
    records=[]
    for era in (2016,2018,2020,2022,2024):
        for i,(a,t,c,l,p,e,k) in enumerate(preds(era,[frac])):
            nn=p[frac]
            end=t-rad if t-rad>a+c else t+rad if t+rad<a-c else None
            cfit=nn if end is None else (nn+end)/2
            records.append(dict(era=era,mask=i,add=a,tls=t,cap=c,li2=l,nnm=nn,gated=cfit,active=int(end is not None),prox_rel=e,iter=k))
    dump(out/"predictions_before_truth.csv",records)
    for z in records: z["target"]=truth(z["era"],z["mask"])
    dump(out/"scored_cases.csv",records)
    ans=[]
    for name,group in [("all",records)]+[(str(k),[z for z in records if z["era"]==k]) for k in (2016,2018,2020,2022,2024)]+[(key,[z for z in records if (z["li2"]>=cutoff)==sel]) for key,sel in (("li_ge_cal_median",True),("li_lt_cal_median",False))]:
        ar={"era":name,"n":len(group),"active":sum(z["active"] for z in group),"corrected_wins":sum(z["active"] and abs(z["gated"]-z["target"])<abs(z["nnm"]-z["target"]) for z in group),"li2_median":np.median([z["li2"] for z in group]) if group else ""}
        for k in ("add","tls","nnm","gated"):
            er=np.array([z[k]-z["target"] for z in group])
            ar[k+"_RMSE"]=np.sqrt(np.mean(er**2)) if len(er) else ""; ar[k+"_MAE"]=np.mean(abs(er)) if len(er) else ""
        ans.append(ar)
    dump(out/"summary.csv",ans)
if __name__=="__main__": main(*sys.argv[1:])
