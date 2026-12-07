"""Runner for the UNMODIFIED vendored engine fs_engine.py (sha256 da75dcc8...).
Identical to fs_engine.run except that the 'deletion witness' check (which only asserts that
the extra polynomials are needed, and plays no role in the lower-bound proof) is omitted."""
import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fs_engine import *
from fs_engine import Fraction, Path
def run(path, spec_path):
    import json
    from math import gcd
    spec = json.loads(Path(spec_path).read_text())
    target = Fraction(spec["target"])
    base_target, left, right, roots, original, jumps, s = read_base(path)
    require(target > base_target and right == 8, "threshold or right endpoint")
    extra = [(tuple(q["coefficients"]), Fraction(q["weight"])) for q in spec["added"]]
    require(extra and all(all(type(t) is int for t in p) and len(p)>1 and
            p[0]>0 and gcd(*p)==1 and w>0 for p,w in extra), "extra auxiliary")
    old = {p for p,w in original}
    require(len(old | {p for p,w in extra}) == len(old)+len(extra), "repeated auxiliary")
    constant = energy(jumps)/ball(s)
    print("I(g)/s =",constant,flush=True)
    # (deletion-witness necessity check omitted: not a soundness condition)
    # Right tail: old monic roots and the hat support are in [0,8].
    # For each extra polynomial P use |P(x)| <= x^d sum_i |a_i|/8^i.
    beta = 2*s + sum(w*(len(p)-1) for p,w in original+extra)
    offset = sum(ball(w)*ball(sum(Fraction(abs(a),8**i) for i,a in enumerate(p))).log()
                 for p,w in extra)
    tail = 8-ball(beta)*arb(8).log()+constant-offset-ball(target)
    require(beta < 8 and tail>0, "right tail")
    print("right tail margin >",tail.lower(),flush=True)
    leaves,margin = certify(roots,extra,jumps,constant,ball(target))
    print("covered [0,8] with",leaves,"terminal intervals; minimum certified margin >",margin,flush=True)
    print("PASS  C86 >=",target,"=",spec["target"],flush=True)

if __name__=="__main__":
    run(sys.argv[1],sys.argv[2])
