"""Only forecast input preparation; does not score hidden outcomes."""
from pathlib import Path
import csv,sys
import numpy as np
from scipy.linalg import svd
from check_unequal_staircase_geometry import config,project,cap
def slope(A):
    _,_,v=svd(A,check_finite=False,full_matrices=False)
    z=v[-1]
    x=-z[:-1]/z[-1] if abs(z[-1])>1e-15 else np.zeros(A.shape[1]-1)
    return x*min(1,2/max(1e-20,np.linalg.norm(x)))
def fit(Y,rr,cc):
    c=config(rr,cc)[-1]
    a,u=project(Y,rr,cc)
    L,s,V=svd(a[1][1],check_finite=False,full_matrices=False)
    L=L[:,:2];V=V[:2].T; S=s[:2]
    up=slope(np.column_stack((a[1][0].T@L,a[2][0][0,:])))
    uh=slope(np.column_stack((a[0][1]@V,a[0][2][:,0])))
    amount=c@np.array([(L[0]*S)@uh,up@(S*V[0]),(up*S)@uh])
    return u,u+amount,*cap(a,c)[:2],s[:2].min(),np.linalg.norm(up),np.linalg.norm(uh)
