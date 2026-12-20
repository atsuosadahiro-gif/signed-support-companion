"""Reproduce Section 6 from Appendix A using exact rational arithmetic."""
from pathlib import Path
from math import comb, prod
import re
from sympy import Matrix, Poly, Rational as F, symbols, floor, ceiling

text = Path(__file__).with_name("main.tex").read_text()
x = symbols("x")
Q = 10**27
lo = F(re.search(r"R_-=\\frac\{(\d+)\}", text)[1], Q)
hi = lo + F(1, 2*Q)
assert 0 < lo and lo**2 < F(3,2) < hi**2
left = F(-6,5)

def interval(p):
    p = Poly(p, x, domain="QQ")
    r = p.rem(Poly(x*x-F(3,2), x, domain="QQ"))
    a = -p.eval(-1)+p.eval(0)-p.eval(1)
    return sorted(a+r.eval(u) for u in (lo,hi))

def certify(p, end):
    # Transform once, then bisect Bernstein coefficients by de Casteljau.
    poly = Poly(p.subs(x,left+(end-left)*x),x)
    coeff = [sum(poly.nth(j)*F(comb(i,j),comb(6,j)) for j in range(i+1))
             for i in range(7)]
    def visit(c,d):
        if min(c)>=0:
            return d
        assert d<110 and c[0]>=0 and c[-1]>=0
        a,b=[c[0]],[c[-1]]
        while len(c)>1:
            c=[(v+w)/2 for v,w in zip(c,c[1:])]
            a.append(c[0])
            b.append(c[-1])
        return max(visit(a,d+1),visit(b[::-1],d+1))
    return visit(coeff,0)

def check(k,A,B,C):
    s=F(1,10**k)
    t=1-s
    z=[A,B,C,t,lo,-F(1,2),F(1,2)]
    assert len(set(z))==7 and min(z)>=left and max(z)==lo
    assert [u for u in z if u>t]==[lo]
    L=[prod((x-v)/(u-v) for v in z if v!=u) for u in z]
    for j in range(7):
        assert Poly(sum(u**j*l for u,l in zip(z,L))-x**j,x).is_zero
    weights=list(map(interval,L))
    assert weights[4][0]>0
    upper=(sum(max(map(abs,w)) for w in weights)-4)/s**2
    rows=[[u**j for j in range(7)] for u in z[:5]]
    rows += [[0]+[j*u**(j-1) for j in range(1,7)] for u in (A,B)]
    coeff=Matrix(rows).inv()*Matrix([-1,1,1,-1,1,0,0])
    P=sum(v*x**j for j,v in enumerate(coeff))
    M=1+s*s*F(100,10**k)
    depths=certify(M-P,hi),certify(M+P,t)
    lower=(interval(P)[0]/M-4)/s**2
    assert lower<=upper
    result=floor(lower*10**6),ceiling(upper*10**6)
    assert result==expected[k]
    result=tuple(map(int,result))
    print(f"k={k}  lower={result[0]//10**6}.{result[0]%10**6:06d}  upper={result[1]//10**6}.{result[1]%10**6:06d}  depths={depths}")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions required. Disable Python optimization.")
    expected={int(k):(F(a)*10**6,F(b)*10**6) for k,a,b in
              re.findall(r"\$10\^\{-(\d)\}\$ & ([\d.]+) & ([\d.]+)",text)}
    nodes=re.findall(r"^(\d) & \$(-?\d+)\$ & \$(-?\d+)\$ & \$(-?\d+)\$",text,re.M)
    assert sorted(expected)==[4,5,6] and [r[0] for r in nodes]==list("456")
    for k,*row in nodes:
        check(int(k),*(F(n,Q) for n in row))
