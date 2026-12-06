"""Enumerate the three signed pair-width patterns and check the sharp determinant example."""
from itertools import combinations,permutations,product
pairs=tuple(combinations(range(4),2))
def main():
    words=set(product((-1,1),repeat=6));sizes=[]
    while words:
        word=min(words);sg=dict(zip(pairs,word));orbit=set()
        for pi in permutations(range(4)):
            for tail in product((-1,1),repeat=3):
                t=(1,)+tail
                orbit.add(tuple(t[i]*t[j]*sg[tuple(sorted((pi[i],pi[j])))] for i,j in pairs))
        assert orbit<=words
        signs={sum(w[pairs.index((i,j))]*w[pairs.index((i,k))]*w[pairs.index((j,k))]<0
                   for i,j,k in combinations(range(4),3)) for w in orbit}
        assert len(signs)==1
        words-=orbit;sizes.append((signs.pop(),len(orbit)))
    assert sorted(sizes)==[(0,8),(2,48),(4,8)]
    # The two-coordinate projections of the sharp example.
    rows=((1,0),(0,1),(0,0),(1,1))
    assert max(abs(a*d-b*c) for a,b in rows for c,d in rows)==1
    assert max(abs(x+y) for x,y in rows)+max(abs(x-y) for x,y in rows)==3
    corners=list(product((-1,1),repeat=4))
    det=lambda x:x[0]*x[3]-x[1]*x[2]
    removed=[x for x in corners if abs(det(x))==2]
    assert len(removed)==8 and all(det(x)==0 for x in corners if x not in removed)
    assert all(sum(abs(a-b) for a,b in zip(x,y))>=4 for x,y in combinations(removed,2))
    mids={tuple(0 if i==j else w for i,w in enumerate(v)) for v in removed for j in range(4)}
    assert len(mids)==32 and all(abs(det(x))==1 for x in mids)
    print('Pair widths:',sorted(sizes),'and equality in the two-row bound.')
if __name__=='__main__':main()
