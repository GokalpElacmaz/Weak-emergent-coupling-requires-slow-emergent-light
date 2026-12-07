import numpy as np, time
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh
st=np.load('ed64_states.npy'); hidx=np.load('ed64_hex.npy'); Ss=np.load('ed64_S.npy'); d=np.load('ed64_d.npy')
S=Ss*4/3   # diamond-loop vector area (site hexagon is the medial hexagon, area ratio 3/4)
N=64; V=4.0; Wv=np.array([[1,1,1],[1,-1,-1],[-1,1,-1]],float)  # rows = wrap vectors
print("T diamond:",np.round(S.T@S/V,6).tolist())
bits=(st>0).astype(np.uint64)
keys=(bits<<np.arange(N,dtype=np.uint64)).sum(1).astype(np.uint64)
o=np.argsort(keys); keys=keys[o]; st=st[o]
P=(st.astype(float)@d)/2
Pk=np.round(P,6)
# sectors
uniq,inv=np.unique(Pk,axis=0,return_inverse=True); inv=inv.ravel()
sizes=np.bincount(inv)
print("sectors:",len(uniq))
# transitions
rows=[];cols=[];hh=[];sg=[]
for h in range(len(hidx)):
    s=st[:,hidx[h]]
    alt=np.array([(-1)**k for k in range(6)])
    cp=(s==alt).all(1); cm=(s==-alt).all(1)
    m=np.uint64(0)
    for i in hidx[h]: m|=np.uint64(1)<<np.uint64(i)
    for c,mask in ((1,cp),(-1,cm)):
        src=np.nonzero(mask)[0]; tgt=np.searchsorted(keys,keys[src]^m); assert (keys[tgt]==keys[src]^m).all()
        rows.append(src);cols.append(tgt);hh.append(np.full(len(src),h));sg.append(np.full(len(src),c))
rows=np.concatenate(rows);cols=np.concatenate(cols);hh=np.concatenate(hh);sg=np.concatenate(sg)
def Hm(b,sel):
    ph=S@b
    amp=-np.exp(1j*sg*ph[hh])
    keep=sel[rows]
    idx=-np.ones(len(st),int); idx[sel]=np.arange(sel.sum())
    r=idx[rows[keep]];c=idx[cols[keep]]
    n=sel.sum()
    return csr_matrix((amp[keep],(c,r)),shape=(n,n))  # <tgt|H|src>
def E0(b,sel,k=1,ret=False):
    H=Hm(b,sel)
    if np.allclose(b,0): H=H.real
    w,v=eigsh(H,k=k,which='SA',tol=1e-10)
    return (w,v) if ret else w.min()
z=np.nonzero((np.abs(uniq)<1e-9).all(1))[0][0]
sel0=(inv==z); print("zero sector size",sel0.sum())
w,v=E0(np.zeros(3),sel0,ret=True); e0=w[0]; print("E0 zero sector",e0, " K_ring per hex =",-e0/64)
# variational check on herm
H0=Hm(np.zeros(3),sel0)
print("hermitian:",abs(H0-H0.conj().T).max())
# gauge test: b = 2pi w1/V
for wi in range(3):
    b=2*np.pi*Wv[wi]/V
    print("2pi-flux test along w%d: E0(b)-E0 ="%(wi+1),E0(b,sel0)-e0)
# twist stiffness
K=-e0/64
for bb in [0.05,0.1,0.2]:
    for n in (np.array([1,0,0]),np.array([1,1,1])/np.sqrt(3)):
        b=bb*n; dE=E0(b,sel0)-e0
        bound=K*np.sum(1-np.cos(S@b))
        print(f"|b|={bb} n={np.round(n,3)}: dE={dE:.6f} varbound={bound:.6f}  rho_m=2dE/(b^2 V)={2*dE/(bb**2*V):.4f}")
# electric sectors
res=[]
for k in range(len(uniq)):
    p2=(uniq[k]**2).sum()
    if 0<p2<=6.01 and sizes[k]>1:
        sel=(inv==k); res.append((p2,sizes[k],E0(np.zeros(3),sel)-e0,tuple(uniq[k])))
res.sort()
for p2,sz,dE,u in res[:12]: print(f"|P|^2={p2:.3f} size={sz} dE={dE:.5f} e^2=dE*V/(2pi|P|^2)={dE*V/(2*np.pi*p2):.4f} P={u}")
