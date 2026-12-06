"""Check the endpoints, the parameter trees and the concrete four-edge example."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
from merger_band import multi, verify

BANDS = (
    ("band_certificate.json", F(31,10), F(159,50)),
    ("joint_certificate.json", F(299,100), F(31,10)),
    ("radial_59_20.json", F(59,20), F(299,100)),
    ("radial_29_10.json", F(29,10), F(59,20)),
    ("radial_57_20.json", F(57,20), F(29,10)),
)


def main():
    here = Path(__file__).resolve().parent
    proved = F(159,50)  # tuned.py checks the unbounded regime above this value.
    for name,total,cap in BANDS:
        path = here/name
        data = json.loads(path.read_text())
        assert (F(data["total"]),F(data["cap"]))==(total,cap)
        assert total<proved and cap>=proved
        verify(path)
        proved = total
    p = tuple(F(n,1000) for n in (984,951,616,616))
    rays = [(3,3,3,4),(3,3,4,3),(1,1,4,4)]
    passed,order = multi([p],F(159,50),range(4),rays,Counter())
    assert passed,order
    from mixed_band import verify_file
    final=here/'mixed_normal.json'
    last=json.loads(final.read_text())
    assert F(last['cap'])==proved and F(last['total'])==F(14,5)
    assert F(last['minimum'])==F(14,5)
    verify_file(final)
    print('Four-edge example passed. Uniform upper endpoint:',last['minimum'],flush=True)

if __name__=="__main__":
    main()
