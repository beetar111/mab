"""Numerical check of the DIY interferometric multiplier.
Two LCDs show bars (data = rows, weights = columns). The two arms meet at a small angle, so the camera records
fringes whose strength in cell (i,j) is a_i*b_j. One exposure adds T laser flashes: C_ij = sum_t a_i(t) b_j(t).
An extra always-on row and column gives the reference. Everything unknown to the 'operator' is random here."""
import numpy as np, sys
N, PX, LAM = 8, 52, 650e-6           # logical size, camera px per cell, mm
CELL = 1.6; dx = CELL/PX             # mm, mm/px on the panel
S = (N+1)*PX
Y, X = np.mgrid[0:S,0:S]*dx
fc = 1/0.20                          # fringe carrier, cycles/mm, at 45 deg
kx = ky = 2*np.pi*fc/np.sqrt(2)

def bench(r, contrast=20):
    """random but fixed imperfections of one build"""
    def smooth(scale, amp):
        z=np.zeros((S,S)); L=S*dx
        for _ in range(8):
            q=r.normal(size=2)*2*np.pi/scale; z+=amp*r.normal()/2*np.cos(q[0]*X+q[1]*Y+r.uniform(0,6.28))
        return z
    c=S*dx/2
    env=lambda: np.exp(-((X-c-r.normal())**2/14**2+(Y-c-r.normal())**2/11**2))
    pit=0.4; ap=((X%pit)>.03)&((Y%pit)>.03)          # LCD pixel gaps
    return dict(ea=env()*ap, eb=env()*ap*r.uniform(.8,1.2), ph=smooth(12,2.0), sp=1+smooth(.8,.15),
                leakA=np.exp(1j*r.uniform(-.6,.6))/np.sqrt(contrast), leakB=np.exp(1j*r.uniform(-.6,.6))/np.sqrt(contrast))

def expose(b, A, B, r, drift, vib, full=0.6, coh=0.8):
    """A,B: T x (N+1) of 0/1. Returns one 12-bit camera frame. drift: rad rms per flash step (random walk)."""
    I=np.zeros((S,S)); phi=r.uniform(0,6.28)
    for a,w in zip(A,B):
        phi+=drift*r.normal()
        fa=np.where(a>0,1,b['leakA']); fw=np.where(w>0,1,b['leakB'])
        Ea=b['ea']*np.repeat(fa,PX)[:,None]; Eb=b['eb']*np.repeat(fw,PX)[None,:]
        vis=coh*np.exp(-vib**2/2)
        I+=(abs(Ea)**2+abs(Eb)**2+2*vis*np.real(Ea*np.conj(Eb)*np.exp(1j*(kx*X+ky*Y+b['ph']+phi))))*b['sp']**2
    e=I/(4*len(A))*full*8000                        # electrons, full well 8000
    e=r.poisson(np.clip(e,0,8000))+3*r.normal(size=e.shape)
    return np.round(np.clip(e/8000,0,1)*4095)/4095*len(A)

win=np.outer(np.hanning(PX-8),np.hanning(PX-8))
def phasor(I):
    d=I*np.exp(-1j*(kx*X+ky*Y)); out=np.zeros((N+1,N+1),complex)
    for i in range(N+1):
        for j in range(N+1):
            out[i,j]=(d[i*PX+4:(i+1)*PX-4,j*PX+4:(j+1)*PX-4]*win).sum()/win.sum()
    return out

def frame(b,A,B,r,**k):
    T=len(A); o=np.ones((T,1)); return phasor(expose(b,np.hstack([A,o]),np.hstack([B,o]),r,**k))
def calibrate(b,r,T,n=6,**k):
    """fit per-cell bilinear response from random known patterns; the always-on corner cell removes the global phase"""
    M=[];P=[]
    for _ in range(n):
        A=r.integers(0,2,(T,N));B=r.integers(0,2,(T,N)); p=frame(b,A,B,r,**k); P.append(p[:N,:N]/p[N,N]); M.append((A,B))
    P=np.array(P); H=np.zeros((N,N,4),complex)
    for i in range(N):
        for j in range(N):
            D=np.array([[A[:,i]@B[:,j],A[:,i].sum(),B[:,j].sum(),T] for A,B in M],float)/T
            H[i,j]=np.linalg.lstsq(D,P[:,i,j],rcond=1e-3)[0]
    return H
def multiply(b,H,A,B,r,**k):
    T=len(A); p=frame(b,A,B,r,**k); P=p[:N,:N]/p[N,N]
    sa=A.sum(0)[:,None]/T; sb=B.sum(0)[None,:]/T
    return np.real((P-H[...,1]*sa-H[...,2]*sb-H[...,3])/H[...,0])*T

if __name__=="__main__":
    print("exact product C = A^T B, 8x8, T=16 flashes; error in counts out of 16")
    for name,k in [("steady bench",dict(drift=.02,vib=.2)),("ordinary table",dict(drift=.1,vib=.5)),("bad: people walking",dict(drift=.4,vib=1.0))]:
        for con in (20,5):
            err=[];ok=[]
            for seed in range(5):
                r=np.random.default_rng(seed); b=bench(r,con); H=calibrate(b,r,16,n=12,**k)
                for _ in range(3):
                    A=r.integers(0,2,(16,N));B=r.integers(0,2,(16,N)); C=multiply(b,H,A,B,r,**k); e=C-A.T@B
                    err+=list(e.ravel()); 
                # demo: eight 4x4 pictures (2 px flipped is hard; 1 flipped here) matched against eight templates
                W=np.array([[int(c) for c in s] for s in ["1111100110011111","0110011001100110","1001011001101001","1111000011110000","1000110011101111","0110111111110110","1010010110100101","1100110000110011"]]).T
                order=r.permutation(8); D=W[:,order].copy()
                for j in range(8): D[r.integers(16),j]^=1
                C=multiply(b,H,D,W,r,**k)
                m=4*C-2*D.sum(0)[:,None]-2*W.sum(0)[None,:]+16      # +/-1 correlation from 0/1 light and known sums
                ok+=list(m.argmax(1)==order)
            err=np.array(err); print(f"  {name:20s} LCD contrast {con:2d}:1  rms error {err.std():.2f}  worst {abs(err).max():.2f}  exact after rounding {np.mean(abs(err)<.5)*100:3.0f}%  pictures matched {np.mean(ok)*100:3.0f}%")
