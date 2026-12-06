"""Interval proof for the C86 auxiliary function. Requires python-flint."""
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
from flint import arb, arb_poly, fmpq, ctx

ctx.prec = 192
ZERO = arb(0)
ONE = arb(1)

def ball(q):
    return arb(fmpq(q.numerator, q.denominator))

def require(test, message):
    if not test:
        raise ValueError(message)

def read_base(path):
    tokens = iter(Path(path).read_text(encoding="ascii").split())
    require(next(tokens) == "SSSH1", "unsupported certificate")
    def rational():
        return Fraction(next(tokens))
    record, left, right = (rational() for _ in range(3))
    roots = []
    polynomials = []
    for _ in range(int(next(tokens))):
        weight = rational()
        degree = int(next(tokens))
        coeff = [int(next(tokens)) for _ in range(degree + 1)]
        require(weight > 0 and coeff[0] == 1, "expected a positive weight and monic Q")
        def at(q):
            ans = 0
            for c in coeff:
                ans = ans*q + c
            return ans
        previous = None
        for _ in range(degree):
            lo, hi = rational(), rational()
            require(0 <= lo <= hi < right and (previous is None or lo > previous), "root order")
            require((lo == hi and at(lo) == 0) or at(lo)*at(hi) < 0, "root bracket")
            roots.append((ball(lo).union(ball(hi)), ball(weight)))
            previous = hi
        polynomials.append((tuple(coeff), weight))
    n = int(next(tokens))
    declared = rational()
    nodes = [rational() for _ in range(n)]
    masses = [rational() for _ in range(n-2)]
    require(next(tokens, None) is None and n >= 3, "input length")
    require(left < nodes[0] and nodes[-1] < right and all(b>a for a,b in zip(nodes,nodes[1:])), "nodes")
    require(min(masses) >= 0 and sum(masses) == declared > 0, "mass")
    heights = [0] + [2*r/(b-a) for r,a,b in zip(masses,nodes,nodes[2:])] + [0]
    slopes = [0] + [(v-u)/(b-a) for a,b,u,v in zip(nodes,nodes[1:],heights,heights[1:])] + [0]
    jumps = [(e, r-l) for e,l,r in zip(nodes,slopes,slopes[1:]) if r != l]
    return record, left, right, roots, polynomials, jumps, declared

def energy(jumps):
    # The input knots are dyadic. Cache the fourth primitive by exact distance.
    D = max(e.denominator for e,c in jumps)
    require(all(D % e.denominator == 0 for e,c in jumps), "common grid")
    sites = [int(e*D) for e,c in jumps]
    weights = [ball(c) for e,c in jumps]
    @lru_cache(maxsize=160000)
    def kernel(k):
        t = arb(k)/D
        t2 = t*t
        return t2*t2*(t.log()-arb(25)/12)/24
    result = arb(0)
    for i,xi in enumerate(sites):
        row = arb(0)
        for j in range(i):
            row += weights[j]*kernel(xi-sites[j])
        result += weights[i]*row
    return 2*result

def G(t):
    if t.is_zero():
        return ZERO
    return t*t*(abs(t).log()/2-arb(3)/4)

def point(x, roots, jumps, energy_per_mass):
    return (x + energy_per_mass - sum(w*abs(x-z).log() for z,w in roots)
            - 2*sum(ball(c)*G(x-ball(e)) for e,c in jumps))

# A panel carries a polynomial lower bound in y=(x-mid)/half. Sources are
# incorporated once they have a convergent Taylor series on the whole panel.
ORDER = 26
HALF = ONE/2
CHILD = tuple(arb_poly([sign*HALF, HALF]) for sign in (-1,1))

def expand(logarithm, d, h, w, coeff):
    """Add the Taylor polynomial, debiting an absolute geometric tail."""
    u = h/d
    ld = abs(d).log()
    if logarithm:
        coeff[0] += w*ld
        power = -w
        for k in range(1,ORDER+1):
            power *= -u
            coeff[k] += power/k
        omitted = abs(power*u)/(ORDER+1)
    else:
        coeff[0] += w*d*d*(ld/2-arb(3)/4)
        coeff[1] += w*h*d*(ld-1)
        coeff[2] += w*h*h*ld/2
        power = w*h*h*u
        for k in range(3,ORDER+1):
            coeff[k] += power/(k*(k-1)*(k-2))
            power *= -u
        omitted = abs(power)/((ORDER+1)*ORDER*(ORDER-1))
    coeff[0] -= omitted/(1-abs(u))

def trace_lower(model, near, m, h, extra):
    a, b, c = model[0], model[1], model[2]
    # Lower quadratics for the near sources. The common quadratic term
    # permits positive and negative curvatures to cancel before bounding.
    for is_log, site, weight in near:
        d = m-site
        dist = abs(d)
        if is_log:
            # weight < 0. Off the root, -log is convex.
            if dist > h:
                a += weight*dist.log()
                b += weight*h/d
                c -= weight*(h/(dist+h))**2/2
            else:
                a += weight*(dist+h).log()
        else:
            if not d.is_zero():
                ld = dist.log()
                a += weight*d*d*(ld/2-arb(3)/4)
                b += weight*h*d*(ld-1)
            if weight > 0:
                if dist > h:
                    bound = (dist-h).log()/2
                else:
                    # For y in [-1,1], the integral form of the remainder
                    # gives y² log(h)/2 + integral (|y|-v) log|d/h ± v| dv.
                    # The negative part integrates to at most 2 on R.
                    # Charge its bound as a constant, independent of y.
                    bound = h.log()/2
                    a -= 2*weight*h*h
            else:
                bound = (dist+h).log()/2
            c += weight*h*h*bound
    # New auxiliaries can have arbitrary roots. Horner encloses them directly.
    panel = arb(m,h)
    for P,weight in extra:
        a -= weight*P(panel).abs_upper().log()
    rest = sum(abs(t) for t in model.coeffs()[3:])
    return a-abs(b)+(c-rest).min(ZERO)

def certify(roots, extras, jumps, constant, target):
    # Cover [0,8]. Including 0 costs nothing since the old factor x is
    # treated by its finite uniform lower bound on panels meeting its root.
    sources = [(True,z,-w) for z,w in roots]
    sources += [(False,ball(e),-2*ball(c)) for e,c in jumps]
    extras = [(arb_poly(list(reversed(p))),ball(w)) for p,w in extras]
    count = 0
    minmargin = None
    def visit(m,h,model,active):
        nonlocal count,minmargin
        near = []
        coeff = [arb(0) for _ in range(ORDER+1)]
        for is_log, site, weight in active:
            d = m-site
            if abs(d) > 4*h:
                expand(is_log,d,h,weight,coeff)
            else:
                near.append((is_log,site,weight))
        combined = model + arb_poly(coeff)
        # Skip leaf tests on coarse panels holding many unresolved sources.
        if len(near) < 40:
            margin = trace_lower(combined,near,m,h,extras)-target
            if margin > 0:
                count += 1
                lower = margin.lower()
                minmargin = lower if minmargin is None else minmargin.min(lower)
                return
        require(h > ONE/2**55, f"unresolved panel centred at {m}, radius {h}")
        for sign,sub in zip((-1,1),CHILD):
            visit(m+sign*h/2,h/2,combined(sub),near)
    visit(arb(4),arb(4),arb_poly([4+constant,4]),sources)
    return count,minmargin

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
    without = point(ball(Fraction(spec["witness_x"])),roots,jumps,constant)
    require(without < ball(target), "deletion witness does not separate the target")
    print("old function at witness =",without,flush=True)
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

if __name__ == "__main__":
    import sys
    run(sys.argv[1],sys.argv[2])
