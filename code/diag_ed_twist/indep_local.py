# Independent rebuild of the local graph from raw pyrochlore geometry (integer coords, a=8 units).
import itertools, numpy as np, sympy as sp
B=[np.array(v) for v in [(0,0,0),(0,2,2),(2,0,2),(2,2,0)]]
def isfcc(v): return all(x%4==0 for x in v) and (sum(v)//4)%2==0
sites=[]
R=3
for x in range(-R*8,R*8+1,4):
  for y in range(-R*8,R*8+1,4):
    for z in range(-R*8,R*8+1,4):
      v=(x,y,z)
      if isfcc(v):
        for s in range(4):
          p=tuple(np.array(v)+B[s])
          if sum(abs(c) for c in p)<=40: sites.append((p,s))
pos={p:s for p,s in sites}
# tetrahedra: up = R + B[*]; down = R - B[*]... up tet centre R+(1,1,1); down tet centre R-(1,1,1)
def up_tet(p):
  s=pos[p]; R0=np.array(p)-B[s]; return [tuple(R0+B[u]) for u in range(4)]
def down_tet(p):
  s=pos[p]; R0=np.array(p)+B[s]; return [tuple(R0-B[u]) for u in range(4)]
t=[tuple(B[u]) for u in range(4)]
d=[down_tet(t[s]) for s in range(4)]
cluster=set(t)|{q for D in d for q in D}
print("cluster size",len(cluster))
# hexagons through t: closed walks site->site where consecutive edges alternate tetra type (up/down)
def nbrs_up(p): return [q for q in up_tet(p) if q!=p]
def nbrs_dn(p): return [q for q in down_tet(p) if q!=p and q in pos]
hexes=set()
for i,j in itertools.combinations(range(4),2):
  # edge i-j in up tet t; continue from j via down tet, then up, down, up, down back to i
  start=t[i]; 
  def walk(path,typ):
    if len(path)==6:
      # close: last->start must be via down tet (since edge0 was up)
      if start in nbrs_dn(path[-1]) and typ=='dn': hexes.add(frozenset(path)); 
      return
    nx = nbrs_dn(path[-1]) if typ=='dn' else nbrs_up(path[-1])
    for q in nx:
      if q in path: continue
      walk(path+[q],'up' if typ=='dn' else 'dn')
  walk([t[i],t[j]],'dn')
hexes=[h for h in hexes]
print("hexagons through t:",len(hexes))
# order each hexagon cyclically
def order(h):
  h=list(h); 
  # build cycle using NN distance^2 = 8 (in units: NN distance sqrt(2)*2 -> 8)
  cyc=[h[0]]; rest=set(h[1:])
  while rest:
    last=cyc[-1]
    nxt=[q for q in rest if sum((a-b)**2 for a,b in zip(last,q))==8]
    # pick one that keeps cycle
    cyc.append(nxt[0]); rest.remove(nxt[0])
  return cyc
H=[order(h) for h in hexes]
# check planarity and far sites
for h in H:
  M=np.array([np.array(q)-np.array(h[0]) for q in h[1:]]); assert np.linalg.matrix_rank(M)==2
far_out=all(sum(1 for q in h if q not in cluster)==2 for h in H)
print("each hexagon has exactly 2 sites outside cluster:",far_out)
# also check that the 4 in-cluster sites are exactly i,j,(d_i,m),(d_j,m)
# local states: ice on t and d0..d3, sigma = +1 pointing up->down centre (Σσ=0 on every tetra)
cl=sorted(cluster); idx={p:k for k,p in enumerate(cl)}
tets=[t]+d
states=[]
for conf in itertools.product((1,-1),repeat=len(cl)):
  pass
