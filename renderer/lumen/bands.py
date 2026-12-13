"""Tabulate 12-node spectral product quadrature for the director V ABI.

The 12 wavelengths are chosen to integrate repeated products of the same
metameric basis, not uniformly spaced bins or measured material spectra.
"""
from pathlib import Path
from scipy.optimize import least_squares
from scipy.interpolate import PchipInterpolator
import numpy as np
import json
from math import comb
ROOT=Path(__file__).resolve().parent

def products(b,degree):
    d=degree
    # Multinomial weights count distinct terms in (R+G+B)**degree.
    return np.array([comb(d,i)*comb(d-i,j)*b[:,0]**i*b[:,1]**j*b[:,2]**(d-i-j)
                     for i in range(d+1) for j in range(d-i+1)]).T

def build():
    ref=np.load(ROOT/'vendor/cie/quadrature.npz')
    w=ref['full_nm'];B=ref['full_primary'];M=ref['full_observer']
    F=PchipInterpolator(w,B)
    x0=np.array([428.,451.,468.,482.,495.,508.,540.,572.,584.,596.,608.,646.])
    edges=np.r_[360.,(x0[:-1]+x0[1:])/2,830.]
    obs0=np.stack([M[:,(w>=lo)&(w<hi)].sum(axis=1) for lo,hi in zip(edges,edges[1:])],axis=1)
    def feature(b):return np.column_stack([products(b,deg) for deg in (2,3,4,5,6)])
    target=M@feature(B)
    def solve(x):
        q=np.maximum(F(x),0);q/=q.sum(axis=1,keepdims=True)
        Phi=feature(q)
        # Constrain linear spectra exactly. Minimize errors in products.
        A=Phi@Phi.T+1e-6*np.eye(12)
        rhs=np.column_stack([target@Phi.T+1e-6*obs0,np.eye(3)])
        kkt=np.block([[A,q],[q.T,np.zeros((3,3))]])
        weights=np.linalg.solve(kkt,rhs.T)[:12].T
        return q,Phi,weights
    def residual(x):
        q,Phi,weights=solve(x)
        return np.r_[(weights@Phi-target).ravel(),.0008*(weights-obs0).ravel(),.000002*(x-x0)]
    r=least_squares(residual,x0,bounds=(edges[:-1]+.05,edges[1:]-.05),gtol=1e-13,ftol=1e-11,max_nfev=800)
    q,Phi,a=solve(r.x)
    errors={str(k):float(np.abs(a@products(q,k)-M@products(B,k)).max()) for k in range(1,8)}
    assert np.allclose(a@q,np.eye(3))
    print('nodes',r.x,'weights',a,'max residual',errors)
    rng=np.random.default_rng(24091848)
    report=dict(wavelength_nm=r.x.tolist(),basis_error=errors)
    for k in (1,2,3,5,7):
        C,D=1,1
        for i in range(k):
            val=rng.random((3,10000))
            C=C*(q@val)
            D=D*(B@val)
        diff=a@C-M@D
        report[f'{k}_factor_random_max']=float(np.abs(diff).max())
        report[f'{k}_factor_random_rms']=float((diff**2).mean()**.5)
    print(report)
    (ROOT/'proofs/bands-qa.json').write_text(json.dumps(report,indent=2)+'\n')
    with open(ROOT/'bands_cie.inl','w') as f:
        f.write('// Derived from CIE 2019, DOI 10.25039/CIE.DS.xvudnb9b & 10.25039/CIE.DS.hjfjmt59.\n')
        f.write('// CC BY-SA 4.0. D65-weighted linear sRGB, moment fit to smooth constrained spectra.\n')
        f.write('// nm '+', '.join('%.3f'%v for v in r.x)+'\n')
        for name,values in [('basis',q),('observer',a.T)]:
            f.write('static __device__ constexpr V '+name+'[12]={\n')
            for row in values:f.write(' {'+','.join('%.9ef'%v for v in row)+'},\n')
            f.write('};\n')
if __name__=='__main__':build()
