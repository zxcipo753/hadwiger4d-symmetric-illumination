"""Independent checker for the 6-pair shell certificate. Only integer set operations."""
from itertools import combinations, permutations, product
import json
from pathlib import Path

coordinates=tuple(range(4))
pairs=tuple(combinations(coordinates,2))


def support_sets(indices):
    return [set(t) for k in range(1,len(indices)+1) for t in combinations(sorted(indices),k)]


def check():
    records=json.loads(Path(__file__).with_name('shell_certificate.json').read_text())
    seen=set()
    checks=0
    for code,numbers in records.items():
        assert len(numbers)<=6 and all(0<=v<256 for v in numbers)
        directed=set()
        for (i,j),symbol in zip(pairs,code):
            if symbol!='.':
                assert symbol in '<>'
                directed.add((i,j) if symbol=='>' else (j,i))
        for perm in permutations(coordinates):
            key=frozenset((perm[i],perm[j]) for i,j in directed)
            if key in seen:
                continue
            seen.add(key)
            out=[{j for i,j in key if i==k} for k in coordinates]
            rays=[]
            for n in numbers:
                boosted={perm[i] for i in coordinates if n&(1<<i)}
                signs=[1]*4
                for i in coordinates:
                    if n&(16<<i):
                        signs[perm[i]]=-1
                rays.append((boosted,signs))
            for state in product((-1,0,1),repeat=4): # -1 zero, 0 fractional, 1 unit
                unit={i for i in coordinates if state[i]==1}
                zero={i for i in coordinates if state[i]==-1}
                if not unit or not zero or state.count(0)>1:
                    continue
                if any(len(out[i]-zero)==1 for i in unit):
                    continue
                allowed=[]
                for a,b in product(support_sets(unit),support_sets(zero)):
                    if len(a)==len(b)==1:
                        continue
                    if len(a)==1 and not b<=out[next(iter(a))]:
                        continue
                    if len(b)==1 and not a<=out[next(iter(b))]:
                        continue
                    allowed.append((a,b))
                if not allowed:
                    continue
                for signs in product((-1,1),repeat=4):
                    if not all(signs[i]==1 for i in zero):
                        continue
                    for boost,s in rays:
                        if len({s[i]*signs[i] for i in coordinates if i not in zero})!=1:
                            continue
                        if all((a<=boost and b-boost) or (a&boost and not b&boost)
                               for a,b in allowed):
                            break
                    else:
                        raise AssertionError((key,state,signs))
                    checks+=1
    assert len(records)==42 and len(seen)==3**6
    print('Half-cube certificate:',len(seen),'labeled contact graphs,',checks,
          'signed grid cases, at most six two-level perturbations.')


if __name__=='__main__':
    check()
