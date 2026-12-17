"""Unequal staircase mask: raw target, profile, and all-positive penalty cap."""
from functools import lru_cache
import numpy as np
from scipy.linalg import helmert,svdvals
from scipy.optimize import brentq

@lru_cache(None)
def flag(s):
    p,q,r=s; N=sum(s); Q=np.zeros((N,N-1)); cs=(0,p-1,p+q-1,N-1)
    Q[:p,:p-1]=helmert(p,full=False).T
    a=np.sqrt(q/(p*(p+q)));k=np.sqrt(r/((p+q)*N))
    Q[:p,p-1]=-a
    Q[p:p+q,p-1]=np.sqrt(p/(q*(p+q)))
    Q[p:p+q,p:p+q-1]=helmert(q,full=False).T
    Q[:p+q,p+q-1]=-k
    Q[p+q:,p+q-1]=np.sqrt((p+q)/(r*N))
    Q[p+q:,p+q:]=helmert(r,full=False).T
    return Q,cs,np.array([a,np.sqrt(1/r+1/(p+q))])

@lru_cache(None)
def config(rr,cc):
    P,a,x=flag(rr);Q,b,y=flag(cc)
    t=np.r_[0,np.cumsum(rr)];w=np.r_[0,np.cumsum(cc)]
    mask=np.zeros((sum(rr),sum(cc)),bool)
    anchor=np.zeros_like(mask,float)
    gam=(rr[1]/(rr[0]+rr[1]))*(cc[1]/(cc[0]+cc[1]))
    for i in range(3):
        for j in range(3-i):
            ix=(slice(t[i],t[i+1]),slice(w[j],w[j+1]))
            mask[ix]=True
            anchor[ix]={(2,0):1,(0,2):1,(0,0):-1+gam,(1,1):gam,(1,0):-gam,(0,1):-gam}[i,j]/(rr[i]*cc[j])
    coef=np.r_[x[0]*y[1],x[1]*y[0],x[1]*y[1]]
    return P,Q,a,b,mask,anchor,coef

def op(A):
    return svdvals(A,check_finite=False)[0] if min(A.shape)>0 else 0.

def project(Y,rr,cc):
    P,Q,a,b,m,W,_=config(rr,cc)
    Y0=np.where(m,Y,0.)
    Z=P.T@Y0@Q
    z=[[Z[a[i]:a[i+1],b[j]:b[j+1]] if i+j<=2 else None for j in range(3)] for i in range(3)]
    return z,float(np.sum(W*Y0))

def cap(z,c):
    H=op(np.hstack(z[0]));P=op(np.vstack([x[0] for x in z]))
    L=np.linalg.norm(z[0][2][:,0]);R=np.linalg.norm(z[2][0][0])
    Hs=np.sqrt(max(0.,(H-L)*(H+L)));Ps=np.sqrt(max(0.,(P-R)*(P+R)))
    amt=np.hypot(c[0],c[2]/2)*H+np.hypot(c[1],c[2]/2)*P
    end=min(Hs,Ps)
    if end<=0:return c[0]*Hs+c[1]*Ps,amt,(Hs,Ps)
    scale=max(Hs,Ps);h,p=Hs/scale,Ps/scale
    def fun(u):return c[0]*np.sqrt(max(0.,h*h-u*u))+c[1]*np.sqrt(max(0.,p*p-u*u))+c[2]*u
    def ds(u):return c[2]-u*(c[0]/np.sqrt(max(1e-300,h*h-u*u))+c[1]/np.sqrt(max(1e-300,p*p-u*u)))
    tmax=min(h,p)
    t=brentq(ds,0.,tmax,xtol=1e-15)
    # Concave tangent bound, including finite bisection error.
    gap=ds(t)
    C=scale*(fun(t)+max(0.,gap*(tmax-t),-gap*t)+2e-14*np.linalg.norm(c))
    return C,amt,(Hs,Ps)

