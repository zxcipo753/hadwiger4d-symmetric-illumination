"""Verify the finite signed contact cover, including all singular coordinate faces."""
from itertools import combinations,permutations,product
from pathlib import Path
import json

axes=tuple(range(4))
pairs=list(combinations(axes,2))
# Each entry records the actual signs in one off-diagonal coordinate of a face.
none=frozenset();plus=frozenset({1});minus=frozenset({-1});both=plus|minus
types=[(none,none),(plus,none),(minus,none),(both,none),(none,plus),(none,minus),
       (none,both),(plus,plus),(minus,minus)]
signs=[(1,)+t for t in product((-1,1),repeat=3)]

def sets(s):
    return tuple(frozenset(A) for k in range(1,len(s)+1) for A in combinations(s,k))

def verify():
    records=json.loads(Path(__file__).with_name('contact_certificate.json').read_text())
    visited=bytearray(9**6)
    cases=0
    large=0
    for code,encoded in records.items():
        pos=[[none]*4 for _ in axes]
        for (i,j),k in zip(pairs,code):
            pos[i][j],pos[j][i]=types[int(k)]
        # Relabel both indices and independently reflect the four axes.
        ids=set()
        for perm in permutations(axes):
            for sig in signs:
                digits=[]
                for i,j in pairs:
                    s=sig[i]*sig[j]
                    a=frozenset(s*v for v in pos[perm[i]][perm[j]])
                    b=frozenset(s*v for v in pos[perm[j]][perm[i]])
                    digits.append(types.index((a,b)))
                ids.add(sum(d*9**k for k,d in enumerate(digits)))
        assert all(not visited[n] for n in ids)
        for n in ids:visited[n]=1
        assert len(encoded)<=6
        large=max(large,len(encoded))
        rays=[]
        for t in encoded:
            assert isinstance(t,int) and 0<=t<128
            s=signs[t//16]
            weights=[int(bool(t&(1<<i))) for i in axes]
            rays.append((s,weights))
        for U in sets(axes):
            for Z in sets(sorted(set(axes)-U)):
                if len(U|Z)<3:continue
                nz=[i for i in axes if i not in Z]
                for ts in product((-1,1),repeat=len(nz)-1):
                    x=dict(zip(nz,(1,)+ts))
                    impossible=any(x[i]*x[j] in pos[i][j] and
                        all(-x[i]*x[k] not in pos[i][k] for k in nz if k not in (i,j))
                        for i in U for j in nz if i!=j)
                    if impossible:continue
                    def helps(ray,weight):
                        if len({ray[i]*x[i] for i in nz})!=1:return False
                        for A,B in product(sets(sorted(U)),sets(sorted(Z))):
                            if len(A)==1:
                                i=next(iter(A))
                                if any(-ray[i]*ray[j] not in pos[i][j] for j in B):continue
                            if len(B)==1:
                                j=next(iter(B))
                                if any(-ray[i]*ray[j] not in pos[j][i] for i in A):continue
                            # Difference of two strictly positive probability averages.
                            gap=min(weight[i] for i in A)-max(weight[j] for j in B)
                            if gap<0:return False
                            if gap==0 and len({weight[k] for k in A|B})==1:return False
                        return True
                    if any(helps(s,(0,0,0,0)) for s in signs):continue
                    assert any(helps(s,w) for s,w in rays),(code,U,Z,ts)
                    cases+=1
    assert all(visited) and len(records)==3519 and large==6
    print("Signed contact types:",len(visited),"labelled patterns,",len(records),
          "orbits,",cases,"residual signed strata; six pairs suffice.")

if __name__=="__main__":
    verify()
