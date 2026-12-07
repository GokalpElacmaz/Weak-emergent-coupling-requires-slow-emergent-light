# Independent ED of QSI ring model on a 64-site BCC-shaped torus (wrap vectors (1,1,1),(1,-1,-1),(-1,1,-1) a).
import numpy as np, itertools, sys, time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
W=np.array([[1,1,1],[1,-1,-1],[-1,1,-1]],float).T   # columns = wrap vectors (a=1)
if len(sys.argv)>1 and sys.argv[1]=='cube2': W=np.diag([2.,1.,1.])  # unused alt
Winv=np.linalg.inv(W)
b=np.array([[0,0,0],[0,.25,.25],[.25,0,.25],[.25,.25,0]])
def red(p):
    f=Winv@p; f-=np.floor(f+1e-9); return tuple(np.round(W@f,6))
# FCC points mod W
fcc=set()
for x,y,z in itertools.product(np.arange(-2,2.01,.5),repeat=3):
    if abs((x+y+z)*2)%2<1e-9 and all(abs(c*2-round(c*2))<1e-9 for c in (x,y,z)):
        fcc.add(red(np.array([x,y,z])))
fcc=sorted(fcc); print("cells",len(fcc))
sites=[]; sid={}
for R in fcc:
    for s in range(4):
        k=red(np.array(R)+b[s]); sid[k]=len(sites); sites.append((np.array(R),s))
N=len(sites); print("N",N)
def S(p): return sid[red(p)]
up=[[S(np.array(R)+b[u]) for u in range(4)] for R in fcc]
down=[[S(np.array(R)-b[u]) for u in range(4)] for R in fcc]
assert sorted(sum(up,[]))==list(range(N)) and sorted(sum(down,[]))==list(range(N))
# hexagons: unwrapped geometry around each up-tetra edge; walk
pos0=[np.array(R)+b[s] for R,s in sites]
def upn(p,s):  R=p-b[s]; return [(R+b[u],u) for u in range(4) if u!=s]
def dnn(p,s):  R=p+b[s]; return [(R-b[u],u) for u in range(4) if u!=s]
hexes={}
for i in range(N):
    p0,s0=pos0[i],sites[i][1]
    def walk(path,typ):
        if len(path)==6:
            p,s=path[-1]
            for q,u in (dnn(p,s)):
                if np.allclose(q,path[0][0]):
                    key=frozenset(S(x) for x,_ in path)
                    if len(key)==6 and key not in hexes:
                        hexes[key]=[ (S(x), x.copy()) for x,_ in path]
            return
        p,s=path[-1]
        for q,u in (dnn(p,s) if typ=='dn' else upn(p,s)):
            if any(np.allclose(q,x) for x,_ in path): continue
            walk(path+[(q,u)],'up' if typ=='dn' else 'dn')
    for q,u in upn(p0,s0): walk([(p0,s0),(q,u)],'dn')
H=list(hexes.values()); print("hexagons",len(H))
# vector areas
Sv=[]
for h in H:
    r=[x for _,x in h]; c=np.mean(r,0); A=sum(np.cross(r[k]-c,r[(k+1)%6]-c) for k in range(6))/2; Sv.append(A)
Sv=np.array(Sv); print("|S_h|^2 set",set(np.round((Sv**2).sum(1),6)))
print("T =",np.round(Sv.T@Sv/(N/16),6).tolist())
hidx=np.array([[i for i,_ in h] for h in H])
# bond vectors d_l (up centre -> down centre) for each site: down centre - up centre = 2*(site - upcentre)
d=np.array([2*(b[s]-b.mean(0)) for _,s in sites])   # = vector from up centre to down centre
# enumerate ice states: DFS over sites ordered, check tetra constraints when complete
order=list(range(N))
tets=up+down
site_tets=[[k for k,T in enumerate(tets) if i in T] for i in range(N)]
t0=time.time()
states=[]
cur=np.zeros(N,int); 
tsum=np.zeros(len(tets),int); tcnt=np.zeros(len(tets),int)
sys.setrecursionlimit(10000)
def dfs(k):
    if k==N: states.append(cur.copy()); return
    i=order[k]
    for v in (1,-1):
        ok=True
        for T in site_tets[i]:
            s2=tsum[T]+v; c2=tcnt[T]+1
            if abs(s2)>4-c2: ok=False;break
        if not ok: continue
        cur[i]=v
        for T in site_tets[i]: tsum[T]+=v; tcnt[T]+=1
        dfs(k+1)
        for T in site_tets[i]: tsum[T]-=v; tcnt[T]-=1
    cur[i]=0
dfs(0)
st=np.array(states,np.int8); print("ice states",len(st),"time",round(time.time()-t0,1))
np.save('ed64_states.npy',st); np.save('ed64_hex.npy',hidx); np.save('ed64_S.npy',Sv); np.save('ed64_d.npy',d)
