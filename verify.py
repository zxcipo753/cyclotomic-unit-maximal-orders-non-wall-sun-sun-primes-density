#!/usr/bin/env python3
"""Exact certificates and finite checks for the accompanying paper. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import gcd, isqrt, comb, lcm
from functools import lru_cache, reduce
from bisect import bisect_right
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

R = F(1, 3)
U, V = F(11, 7), F(3, 7)
CUTOFF, STEPS = F(1, 80), 126
CAP, END = F(1), F('12.7779')
SCALES = [(F(b),F(w)) for b,w in zip(
   '1 4.2973 6.9328 17.874 24.262 28.797 74.229 98.955 117.85 308.89 401.55 471.42 507.88 1386 1624.8 1957.8 7487.3'.split(),
   '2.5382 2.3626 .1003 2.1942 .0573 .2369 1.9089 .2095 .4041 1.4661 .4901 .4044 .2583 .8425 .7795 .9897 2.5695'.split())]


# Exact, continuous, piecewise affine functions on [0,15].
class Graph:
    def __init__(self, pairs):
        self.x, self.y = [], []
        for x, y in pairs:
            x, y = F(x), F(y)
            if self.x:
                assert x > self.x[-1]
            if len(self.x) >= 2:
                a,b = self.x[-2:]
                c,d = self.y[-2:]
                if (x-b)*(d-c) == (b-a)*(y-d):
                    self.x.pop()
                    self.y.pop()
            self.x.append(x)
            self.y.append(y)
        assert self.x[0] == 0 and self.x[-1] == 15

    def __call__(self, t):
        if t > 15:
            assert self.y[-1] == 0
            return F(0)
        assert t >= 0
        i = min(len(self.x)-1, bisect_right(self.x, t))
        a,b = self.x[i-1:i+1]
        c,d = self.y[i-1:i+1]
        return c+(d-c)*(t-a)/(b-a)

    def scaled(self, b):
        return Graph((t, self(t*b)) for t in sorted({x/b for x in self.x} | {F(15)}))

    def arithmetic(self, other, fn):
        if isinstance(other, Graph):
            return Graph((t, fn(self(t), other(t))) for t in sorted(set(self.x+other.x)))
        return Graph((x,fn(y,other)) for x,y in zip(self.x,self.y))

    def __mul__(self, z):
        return self.arithmetic(z, lambda a,b: a*b)

    __rmul__ = __mul__

    def __sub__(self, z):
        return self.arithmetic(z, lambda a,b: a-b)

    def __rsub__(self, z):
        return self.arithmetic(z, lambda a,b: b-a)

    def __add__(self, z):
        return self.arithmetic(z, lambda a,b: a+b)

    __radd__ = __add__

    def positive(self):
        pts = [(self.x[0], max(0,self.y[0]))]
        for a,b,c,d in zip(self.x,self.x[1:],self.y,self.y[1:]):
            if c*d < 0:
                pts.append((a-c*(b-a)/(d-c),0))
            pts.append((b,max(0,d)))
        return Graph(pts)

    def area(self, a=0, b=15):
        xx = [F(a)]+[x for x in self.x if a<x<b]+[F(b)]
        return sum((t-s)*(self(s)+self(t))/2 for s,t in zip(xx,xx[1:]))


def low(*args):
    return reduce(lambda a,b: a-(a-b).positive(),args)


def high(*args):
    return reduce(lambda a,b: a+(b-a).positive(),args)


def profile(t):
    a,b = sorted((R,t))
    x = Graph([(0,0),(15,15)])
    r = low((1-b)*x,U,x-V,2*x-U).positive()
    s = low(a*x,V,x-U).positive()
    j = low(x, low(b*x,V)+low((1-a)*x,U))
    H = (j-1-(b-a)*x*F(1,2)).positive()
    S = (H-s).positive()
    ell = low((1-a)*x,U,2*x-U,x-low(b*x,V))
    E = (ell-high(b*x,V,U-x)).positive()
    assert not (r-ell).positive().area(1,15)
    assert not H.area(0,1) and not E.area(0,1)
    save = high(E,S)
    gap = high(E,H)-save
    g = 2-r-s-save
    widths = []
    for parity,tau in enumerate((a,1-b)):
        terms = [x*tau]
        for k in range(STEPS+1):
            f = (U if (parity+k)%2 else V)-k*x
            terms.append(high(f,-1*f))
        # Divide-and-conquer lower envelope of the distance functions.
        while len(terms)>1:
            terms=[low(*terms[i:i+2]) for i in range(0,len(terms),2)]
        w=terms[0]
        widths.append(w)
        assert (STEPS+1-tau)*CUTOFF>U
    bonus = (high(*widths)-r-s).positive().area(CUTOFF,1)
    assert min(gap.y)>=0 and gap.y[-1]==0 and g.y[-1]==0
    if t == F(1,5):
        assert g.area()==F(635,1176) and F('0.087687')<bonus<F('0.087688')
    else:
        assert g.area()==F(9759,2744) and F('0.117731')<bonus<F('0.117732')
        assert (save-S).area()==F(765,71344)
        assert (high(E,H)-H).area()==F(8,4459)
    print('  endpoint',t,'cost before reflection',g.area(),'bonus',float(bonus),
          'ordinary and exceptional areas saved by odd vectors:',
          (save-S).area(),(high(E,H)-H).area())
    return g.area()-bonus, gap


def five():
    (c1,h1),(c2,h2) = [profile(t) for t in [F(1,5),F(3,5)]]
    G,h = (c1+c2)/2, (h1+h2)*F(1,2)
    print('  h knots',[(str(x),str(y)) for x,y in zip(h.x,h.y)])
    print('  G',float(G),'integral of h',h.area(),'logarithmic',float(1-G/h.area()))
    total = sum(w*h.scaled(b) for b,w in SCALES)
    penalty = sum(w/b for b,w in SCALES)
    I = low(total,CAP).area(0,END)
    # Independent integration by summing jumps in the slopes and using
    # the antiderivative of min(1,y) on each segment.
    jumps={}
    for a,b,c,d in zip(h.x,h.x[1:],h.y,h.y[1:]):
        for scale,w in SCALES:
            jumps[a/scale]=jumps.get(a/scale,0)+w*scale*(d-c)/(b-a)
            jumps[b/scale]=jumps.get(b/scale,0)-w*scale*(d-c)/(b-a)
    def primitive(z):
        return z*z/2 if z<=1 else z-F(1,2)
    chk=y=t=slope=F(0)
    for x in sorted({z for z in jumps if z<END}|{END}):
        val=y+slope*(x-t)
        chk+=(x-t)*min(y,1) if val==y else (primitive(val)-primitive(y))/slope
        t,y,slope=x,val,slope+jumps.get(x,0)
    assert chk==I and CAP==1
    answer = (I-G*penalty)/(CAP*END)
    loss = V*sum(w for b,w in SCALES)/CAP
    print('  clipped area',float(I),'scale sum',float(penalty))
    print('  lower density',float(answer),'height multiplier',loss,float(loss))
    assert list(zip(h.x,h.y)) == [(0,0),(U,0),(F(15,8),F(17,112)),(F(15,7),F(3,14)),
        (F(15,4),V),(F(30,7),V),(F(15,2),F(3,14)),(F(60,7),F(3,14)),(15,0)]
    assert F('1.94551') < G < F('1.94552') and h.area()==F(4343,1568) and max(h.y)==V
    assert 1-F('1.94552')/h.area()>F('.29758')
    assert I>F('8.77647') and penalty<F('3.27634') and loss==F(534363,70000)<F('7.634')
    assert answer>(F('8.77647')-F('1.94552')*F('3.27634'))/(CAP*END)>F('.188003')>F(3,16)
    # The printed prefix and the gap quoted in Sections 8 and 9.
    assert F('0.1880050502') < answer < F('0.1880050503')
    assert 0 < F(101,536)-answer < F('0.00043')
    assert F('0.2975891299') < 1-G/h.area() < F('0.2975891300')
    r = F(53,4)
    assert h.area(0,r)==h.area()-(15-r)**2/60
    assert (h.area(0,r)-F('1.94552'))/(V*r)>F('.13616')
    print('  single scale at X=53D/4',float((h.area(0,r)-G)/(V*r)))
    assert all(w>0 and b>=1 for b,w in SCALES) and len(SCALES)==17
    obstruction(h,G)
    return G,h,answer,loss


def obstruction(h,G):
    # The marked intervals in Section 9. At phase 1 <= x <= b
    # only exponents 0,1,2 can intersect the support of h.
    a,b=F(3,8),F(87,20)
    assert a*b>1 and h.x[1]>1 and a*b**3>15
    cuts=sorted({F(1),b}|{t/c for t in h.x for i in range(3)
                          for c in (b**i,a*b**i) if 1<t/c<b})
    def mass(x):
        return sum(h.area(min(15,a*b**i*x),min(15,b**i*x)) for i in range(3))
    def deriv(x):
        return sum(b**i*(h(b**i*x)-a*h(a*b**i*x)) for i in range(3))
    pts=cuts[:]
    for y,z in zip(cuts,cuts[1:]):
        if deriv(y)>0>deriv(z):
            pts.append(y+(z-y)*deriv(y)/(deriv(y)-deriv(z)))
    peak,at=max((mass(x),x) for x in pts)
    assert (len(cuts),len(pts))==(18,20)
    assert peak==F(374842331,192686816)<F('1.94535')<G
    assert at==F(2522400,860209)
    assert (a*b-1)/(b-1)==F(101,536)<F('.18844')
    print('  obstruction maximum and phase',peak,at,'model lower density',F(101,536))


# Balanced indices. Between consecutive cuts J is affine. Integrate
# the positive part after the rank charge by elementary triangles.
def Jarea(t):
    a,b = sorted((t,R))
    L = b-a
    def val(x):
        return min(x,min(1,b*x)+min(1,(1-a)*x))-1-x*L/2
    # The possible nonconstant pieces of J are x, 1+b*x, 1+(1-a)*x,
    # (1+b-a)*x. The last is at least x everywhere.
    xs = sorted({F(0),F(2),1/b,1/(1-a),1/a,1/(1-b),2/L})
    s = 0
    for x,y in zip(xs,xs[1:]):
        z,w = val(x),val(y)
        assert 2*val((x+y)/2)==z+w
        if z*w<0:
            s+=(y-x)*max(z,w)**2/(2*abs(z-w))
        else:
            s+=(y-x)*(max(z,0)+max(w,0))/2
    return s


def cost(c):
    return F(3,2) if c>=F(1,2) else 1/(2*c*(1-c))-F(1,2)


def balanced():
    minima = {}
    count = 0
    for d in range(5,301,2):
        if d%3==0:
            continue
        ts = [F(k,d) for k in range(1,d,2) if gcd(k,d)==1]
        m = len(ts)
        J = [j for j in range(1,d//2+1) if gcd(j,d)==1]
        assert len(J)==m
        assert sorted(min(abs(d-3*j),d-abs(d-3*j)) for j in J)==J
        T = F(d,2*m)*sum(F(1,j) for j in J)
        cap = sum(1/abs(t-R) for t in ts)/m
        assert cap >= 2*T
        H = G = 0
        for t in ts:
            a,b=sorted((R,t))
            ub=1/(b-a)
            h=Jarea(t)
            g=cost(a)+cost(1-b)
            assert ub-3 <= h <= ub
            assert g<=F(5,4)+1/(2*t*(1-t))
            H+=h
            G+=g
        E=(H-G)/m
        assert G/m<=T+F(9,4)
        assert E>=T-F(21,4) and E>F(1,4), (d,E)
        minima[d]=E
        count+=m
    assert sum(F(1,i) for i in range(1,151))>F(11,2)
    d=min(minima,key=minima.get)
    assert (len(minima),count,d,minima[d])==(99,6843,5,F(1429,4368))
    print('  balanced moduli, endpoints, minimum d and excess',len(minima),count,d,minima[d])


def primes(n):
    return [p for p in range(2,n+1) if all(p%i for i in range(2,isqrt(p)+1))]


def mod(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p


def fib_quotient(p):
    s = 1 if p%5 in (1,4) else -1
    a,b=0,1
    for _ in range(p-s):
        a,b=b,a+b
    assert a%p==0
    return (s*a//p)%p


def endpoint(t,p):
    c,d=t.numerator,t.denominator
    k=(c*pow(p,-1,d))%d
    assert k
    return F(k if k%2 else d-k,d)


@lru_cache(None)
def coordinates(d,p):
    # Compute the quotient in F_p[X]/(X^d-1) by binomial expansion
    # and multiply by (1+X^p)^{-1} = sum (-X^p)^j / 2.
    poly=[0]*d
    for i in range(1,p):
        b=comb(p,i)
        assert b%p==0
        poly[i%d]+=b//p
    q2=(pow(2,p-1,p*p)-1)//p
    out=[]
    for h in range(d):
        coeff=sum((-1)**j*poly[(-h-p*j)%d] for j in range(d))*pow(2,-1,p)%p
        out.append((d*coeff-q2)%p)
    assert out[0]==0 and sum(out)%p==0
    return out


def harmonics():
    cases=zeros=0
    for p in primes(211)[2:]:
        alt=[0]
        for i in range(1,p):
            alt.append((alt[-1]+(-1)**i*pow(i,-1,p))%p)
        assert alt[p//3]==alt[-1]
        for d in range(3,46,2):
            if d%p==0:
                continue
            z=coordinates(d,p)
            for h in range(1,d):
                k=h*pow(p,-1,d)%d
                k=k if k%2 else d-k
                assert z[h]==z[d-h]==(alt[p//3]-alt[k*p//d])%p
                g=gcd(h,d)
                assert z[h]==coordinates(d//g,p)[h//g]
                cases+=1
                zeros+=int(d//g>3 and z[h]==0)
            if d==5:
                assert (2*z[1]-5*fib_quotient(p))%p==0
                assert (z[3]+z[1])%p==0
    assert zeros>0
    print('  Fourier coordinates, zeros away from reduced modulus 3',cases,zeros)


# Exact arithmetic in (Z/M)[X]/Phi_m(X). Polynomials use ascending powers.
@lru_cache(None)
def cyclo(m):
    a=[-1]+[0]*(m-1)+[1]
    for d in range(1,m):
        if m%d:
            continue
        f=cyclo(d)
        quotient=[0]*(len(a)-len(f)+1)
        for i in reversed(range(len(quotient))):
            q=a[i+len(f)-1]
            quotient[i]=q
            for j,x in enumerate(f):
                a[i+j]-=q*x
        assert not any(a)
        a=quotient
    assert len(a)-1==sum(gcd(m,j)==1 for j in range(m))
    return tuple(a)


@lru_cache(None)
def lower_terms(m):
    return [(j,t) for j,t in enumerate(cyclo(m)[:-1]) if t]


def rem(m,a,M):
    f=cyclo(m)
    n=len(f)-1
    terms=lower_terms(m)
    a=list(a)+[0]*max(0,n-len(a))
    for i in range(len(a)-1,n-1,-1):
        c=a[i]%M
        if c:
            for j,x in terms:
                a[i-n+j]-=c*x
    return tuple(t%M for t in a[:n])


def mult(m,a,b,M):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                z[i+j]+=x*y
    return rem(m,z,M)


def power(m,a,k,M):
    z=rem(m,[1],M)
    while k:
        if k%2:
            z=mult(m,z,a,M)
        a=mult(m,a,a,M)
        k//=2
    return z


def conjugate(m,a,j,M):
    z=[0]*m
    for i,c in enumerate(a):
        z[i*j%m]+=c
    return rem(m,z,M)


def minus_one(m,x,p):
    # Return (x-1)/p mod p given a canonical representative mod p^2.
    y=list(x)
    y[0]-=1
    assert all(t%p==0 for t in y)
    return [t//p%p for t in y]


def defect_minus(m,p):
    # (1-X^p)^(-1) = -sum i X^(pi) /m at a nontrivial mth root
    M=p*p
    z=[0]*m
    for i in range(m):
        z[p*i%m]=-i*pow(m,-1,M)%M
    inv=rem(m,z,M)
    y=power(m,[1,-1],p,M)
    return minus_one(m,mult(m,y,inv,M),p)


def eligible(j,l):
    return any(pow(j,i,l) in {2,l-2} for i in range(1,l))


def rings():
    norm_cases=order_cases=ratio_cases=0
    for l in [5,7,11,13,17]:
        for p in [q for q in primes(67) if q>l][:4]:
            base=defect_minus(l,p)
            moved=conjugate(l,base,2,p)
            assert (tuple(base)!=moved)==any(coordinates(l,p))
            if tuple(base)==moved:
                continue
            for m in range(l,211,l):
                extra=[q for q in primes(m) if m%q==0 and q!=l]
                if m%p==0 or not all(eligible(q,l) for q in extra):
                    continue
                A=defect_minus(m,p)
                assert any(A)
                # Trace by all automorphisms over the prime subfield conductor.
                acc=[0]*len(A)
                for j in range(1,m,l):
                    if gcd(j,m)==1:
                        acc=[(a+b)%p for a,b in zip(acc,conjugate(m,A,j,p))]
                rhs=base[:]
                for q in extra:
                    rhs=[(a-b)%p for a,b in zip(rhs,conjugate(l,rhs,pow(q,-1,l),p))]
                embed=[0]*m
                for i,x in enumerate(rhs):
                    embed[i*(m//l)]=x
                assert tuple(acc)==rem(m,embed,p) and any(acc)
                norm_cases+=1
                for j in range(2,min(m,15)):
                    if gcd(j,m)==1 and eligible(j,l):
                        assert conjugate(m,A,j,p)!=tuple(A)
                        ratio_cases+=1
                if m>35:
                    continue
                f=next(k for k in range(1,m) if pow(p,k,m)==1)
                for a in ([1,1],[1,-1],[0,1]+[0]*(m-3)+[1]):
                    z=power(m,a,p**f-1,p**4)
                    assert any(minus_one(m,z,p))
                    one=rem(m,[1],p**4)
                    for k in range(1,4):
                        assert all((u-v)%p**k==0 for u,v in zip(z,one))
                        assert any((u-v)%p**(k+1) for u,v in zip(z,one))
                        z=power(m,z,p,p**4)
                    assert z==one
                    order_cases+=1
    print('  norms, ratio defects, unit order lifts through p^4',norm_cases,ratio_cases,order_cases)


@lru_cache(None)
def raw(a,z):
    pairs=[(j,1/(j-z)) for j in range(2-a,a+1,2)]
    return sum(v if j>0 else -v for j,v in pairs),sum(v*v for j,v in pairs)


@lru_cache(None)
def data(a,t):
    s,v=raw(a,R)
    x,y=raw(a,t)
    return s-x,v-y


def matrix(a,b,t,target):
    s,v=data(a,t)
    if a==b:
        return v/a
    return (2*(s-data(b,t)[0])+4*target*(b%2-a%2))/(b*b-a*a)


def translated(a,z,p):
    delta=-p*endpoint(z,p)
    s,v=raw(a,delta)
    for m in range(0,int(-delta)+1,2):
        w=m+delta
        s+=2*w/(w**2-a*a)
        v-=4*a*w/(w*w-a*a)**2
    for j in range(a%2,int(-delta)+1,2):
        s-=2/(j+delta)
    return s,v


def local_blocks():
    trans=entries=signs=0
    for t in [F(1,5),F(3,5),F(1,7),F(5,7),F(9,11),F(11,17),F(1,25),F(33,35)]:
        for p in [q for q in primes(79) if q>t.denominator][:10]:
            rho=endpoint(t,p)
            a,b=sorted([R,rho])
            eta=1 if R>rho else -1
            wanted=coordinates(t.denominator,p)[t.numerator]
            for i in [1,2,p//2,p-1,p,p+2]:
                for z in [R,t]:
                    assert raw(i,z)==translated(i,z,p)
                    trans+=1
            T=[m for m in range(2,p,2) if a*p<m<b*p]
            I=[i for i in range(1,p) if i<((1-a) if i%2 else b)*p]
            Z={}
            W={}
            for i in I:
                s,v=data(i,t)
                pole=i>((1-b) if i%2 else a)*p
                W[i]=p if pole else 1
                if pole:
                    m0=p-i if i%2 else i
                    c=eta/(1-b) if i%2 else -eta/a
                    assert m0 in T and mod(p*s-c,p)==0
                    Z[i]=[mod(c/(2*eta*m),p) if m==m0 else 0 for m in T]
                else:
                    Z[i]=[pow(m*m-i*i,-1,p) for m in T]
                diag=v*(1 if R>t else -1)
                assert diag>2*abs(R-t) if i%2 else diag< -2*abs(R-t)
                off=sum(abs(i*matrix(i,j,t,0)) for j in I if j!=i and (i-j)%2==0)
                assert off<abs(diag)
                signs+=1
            for i,j in product(I,repeat=2):
                if i%2!=j%2 and i+j>=p:
                    continue
                predicted=-4*eta*sum(m*c*d for m,c,d in zip(T,Z[i],Z[j]))
                for target in (F(wanted),F(-3,2)):
                    actual=mod(W[i]*W[j]*matrix(i,j,t,target),p)
                    change=0 if i==j else mod(4*(target-wanted)*(j%2-i%2)*W[i]*W[j]/(j*j-i*i),p)
                    assert (actual-change-predicted)%p==0
                    entries+=1
    print('  translations, parity rows, weighted block entries',trans,signs,entries)


def det(A):
    # Clear rational row denominators, then use integer Bareiss elimination.
    rows=[]
    c=1
    for row in A:
        b=lcm(*(x.denominator for x in row))
        rows.append([x.numerator*(b//x.denominator) for x in row])
        c*=b
    prev=1
    for i,row in enumerate(rows[:-1]):
        assert row[i]
        for r in rows[i+1:]:
            for j in range(i+1,len(A)):
                r[j],rem0=divmod(r[j]*row[i]-r[i]*row[j],prev)
                assert rem0==0
        prev=row[i]
    return F(rows[-1][-1],c)


def val(z,p):
    assert z
    v=0
    while z%p==0:
        z//=p
        v+=1
    return v


def shape(n):
    return list(range(1,22*n,2))+list(range(2,6*n+1,2))


def weights(n,I,p,a,b):
    odd=min((1-b)*p,p-6*n,2*p-22*n)
    even=min(a*p,p-22*n)
    return {i:(1 if i<(odd if i%2 else even) else p) for i in I}


def odd_cut(n,p,a,b):
    return (min(22*n,(1-a)*p,2*p-22*n,p-min(6*n,b*p)),
            max(b*p,22*n-p))


def boundary_examples():
    # The odd cutoff is open. A closed cutoff would repeat node 24.
    D, p, t = 56, 89, F(1, 5)
    a, b = sorted((R, endpoint(t, p)))
    ce = min(V*D, b*p)
    co = min(U*D, (1-a)*p, p-ce)
    assert (ce, co) == (24, 65)
    assert (co**2-ce**2) % p == 0 and ce == p-co
    block = [i for i in shape(D//14) if (i < co if i%2 else i <= ce)]
    assert len({i*i % p for i in block}) == len(block)
    # Equal reductions of K can have different determinant valuations.
    p = 13
    assert coordinates(5,p)[1] == 12
    for z, numer, e in [(142,-1286611196,2),(2001,-259173560516,3)]:
        K = [[i*matrix(i,j,t,F(z)) for j in (1,2)] for i in (1,2)]
        w = F(397,270)-F(4,3)*z
        assert K == [[F(11,16),w],[2*w,F(-32296,2025)]]
        assert z % p == 12 and det(K) == F(numer,18225)
        assert val(numer,p) == e and 18225 % p
    print('  strict cutoff at p=89 and two matching lifts at p=13')


def determinants():
    cases=matches=denominators=0
    for n in [1,2,3]:
        D=14*n
        I=shape(n)
        primes_used=[p for p in primes(15*D) if p*p>50*D]
        for t in [F(1,5),F(3,5)]:
            c=0
            modulus=1
            # Force simultaneous genuine matches of the affine parameter.
            for p in primes_used[:10]:
                z=coordinates(5,p)[t.numerator]
                c+=modulus*((z-c)*pow(modulus,-1,p)%p)
                modulus*=p
            targets=[F(0),F(3,primes_used[0]*primes_used[3]),F(c)]
            for target in targets:
                M=[[i*matrix(i,j,t,target) for j in I] for i in I]
                det0=det(M)*target.denominator**(6*n)
                assert det0
                for p in primes_used:
                    a,b=sorted((R,endpoint(t,p)))
                    T=[m for m in range(2,p,2) if a*p<m<b*p]
                    W=weights(n,I,p,a,b)
                    ce=min(6*n,b*p)
                    co=min(22*n,(1-a)*p,p-ce)
                    J=[j for j in I if (j<co if j%2 else j<=ce)]
                    match=(target.denominator*coordinates(5,p)[t.numerator]-target.numerator)%p==0
                    charge=0 if match else 2*sum(j%2==0 and W[j]==1 for j in J)
                    need=max(0,2*len(J)-D-len(T)-charge)
                    cut,d=odd_cut(n,p,a,b)
                    if cut>max(6*n,d):
                        nv=sum(i%2 and i<cut for i in I)
                        nc=int(d/2)+1+sum(i%2==0 and i>d for i in I)
                        need=max(need,2*(nv-nc))
                    actual=val(det0.numerator,p)-val(det0.denominator,p)+2*sum(v==p for v in W.values())
                    assert actual>=need,(p,t,n,actual,need)
                    cases+=1
                    matches+=match
                    denominators+=target.denominator%p==0
    assert matches>=60 and denominators==12
    print('  homogenized determinant valuations, matches, denominator primes',cases,matches,denominators)


def null(matrix0,n,p):
    # Intersect a free space with one linear equation at a time.
    basis=[[int(i==j) for j in range(n)] for i in range(n)]
    for f in matrix0:
        s=[sum(a*b for a,b in zip(f,v))%p for v in basis]
        if any(s):
            i=next(i for i,x in enumerate(s) if x)
            e=basis.pop(i)
            r=pow(s.pop(i),-1,p)
            for j,y in enumerate(s):
                if y:
                    t=y*r%p
                    basis[j]=[(a-t*b)%p for a,b in zip(basis[j],e)]
    return basis


def odd_supports():
    cases=vec=pairs=0
    types=set()
    for n in [4,6,8]:
        I=shape(n)
        for p in primes(4*14*n)[::2]:
            if p<=14*n or p*p<=50*14*n:
                continue
            for t in (F(1,5),F(3,5)):
                a,b=sorted((R,endpoint(t,p)))
                cut,d=odd_cut(n,p,a,b)
                if cut<=max(d,6*n):
                    continue
                W=weights(n,I,p,a,b)
                Y=[i for i in I if i%2 and i<cut]
                constraints=[]
                for m in range(0,int(d)+1,2):
                    if a*p<m<b*p:
                        constraints.append([mod(W[i]/((m-b*p)**2-i*i),p) for i in Y])
                    else:
                        constraints.append([W[i]*pow(m*m-i*i,-1,p)%p for i in Y])
                for j in I:
                    if j%2==0 and j>d:
                        constraints.append([mod(W[j]*W[i]*matrix(i,j,t,F(4,3)),p) for i in Y])
                basis=null(constraints,len(Y),p)
                assert 2*len(basis)>=cut-max(d,6*n)-4
                if not basis:
                    continue
                # Input sums are evaluated only once per index. Form the actual
                # restricted columns mod p^2, retaining both factors when a
                # squared difference is divisible by p.
                P=p*p
                sv={i:(mod(W[i]*(data(i,t)[0]+2*F(4,3)*(i%2==0)),P),
                       mod(W[i]**2*data(i,t)[1],P)) for i in I}
                def entry(i,j):
                    if i==j:
                        return sv[i][1]*pow(i,-1,P)%P
                    d=j*j-i*i
                    if not d%p:
                        return mod(W[j]*W[i]*matrix(i,j,t,F(4,3)),P)
                    return (2*(W[j]*sv[i][0]-W[i]*sv[j][0])*pow(d,-1,P))%P
                cols={j:[entry(i,j) for i in Y] for j in I}
                for i in (Y[0],Y[-1]):
                    for j in (I[0],I[-1]):
                        assert entry(i,j)==mod(W[i]*W[j]*matrix(i,j,t,F(4,3)),P)
                for y in basis:
                    inner={j:sum(u*v for u,v in zip(y,z))%(p*p) for j,z in cols.items()}
                    assert all(w%p==0 for w in inner.values())
                    for z in basis:
                        assert sum(u*inner[i] for u,i in zip(z,Y))%(p*p)==0
                        pairs+=1
                    vec+=1
                cases+=1
                types.add((a,p<22*n))
    assert {a for a,_ in types}=={F(1,5),F(1,3)}
    print('  odd supports, vectors, pairings',cases,vec,pairs)


def unit_orbits():
    # Span of actual conjugate defects in the full cyclotomic residue ring.
    # Individual products of conjugates are projected modulo Phi_r.
    cases=products=nonzero=0
    for ell in [5,7,11,23,47,59]:
        r=(ell-1)//2
        assert r in primes(ell)
        g=next(j for j in range(2,ell)
               if len({pow(j,h,ell) for h in range(ell-1)})==ell-1)
        for p in [p for p in primes(191) if p>ell]:
            base=defect_minus(ell,p)
            moved=conjugate(ell,base,2,p)
            Avec=conjugate(ell,[(x-y)%p for x,y in zip(moved,base)],2,p)
            assert any(Avec)==any(coordinates(ell,p))
            if not any(Avec):
                continue
            cols=[conjugate(ell,Avec,pow(g,i,ell),p) for i in range(r)]
            assert all(sum(v)%p==0 for v in zip(*cols))
            rank=r-len(null(list(zip(*cols)),r,p))
            e=next(i for i in range(1,r) if pow(p,i,r)==1)
            assert rank>=e and rank%e==0 and rank<r
            cases+=1
            # For A^k * sigma(A), the integer Phi_r(-k) is a multiple
            # (up to sign) of the polynomial k+X modulo Phi_r.
            for k in [1,2,3,-3,p-1]:
                n=sum((-k)**j for j in range(r))
                z=any((k*x+y)%p for x,y in zip(cols[0],cols[1]))
                assert z or n%p==0
                products+=1
                nonzero+=z
    assert 0<nonzero<products
    print('  conjugate spans, products, nonzero product defects',cases,products,nonzero)


def scaled_table(p,t,limit,target):
    # Compute p*S' and p^2*V* by direct scaled reciprocal sums, including
    # the affine target. Every elementary denominator is smaller than p^2.
    P=p*p
    def recip(j,z):
        r=abs(z.denominator*j-z.numerator)
        assert 0<r<P
        if r%p==0:
            return z.denominator*pow(r//p,-1,P)%P
        return p*((z.denominator*pow(r,-1,p))%p)
    S=[0]*(limit+1)
    V2=[0]*(limit+1)
    for a in range(1,limit+1):
        if a>2:
            S[a],V2[a]=S[a-2],V2[a-2]
        elif a==2:
            S[a]=mod(2*p*target,P)
        for j in ([a] if a==1 else [a,2-a]):
            u=recip(j,R)
            v=recip(j,t)
            S[a]=(S[a]+u-v)%P
            V2[a]=(V2[a]+u*u-v*v)%P
    return S,V2


def reflection():
    cases=group_count=pairs=largest=0
    parities=set()
    for p in [101,197,503,1103,4093]:
        assert p in primes(4093)
        ns={int(p*F(k,140))+1 for k in [10,11,12,13,15,16,19,23,27,31,39,53,73,97,141,181,199]}
        if p==4093:
            ns={int(p*F(k,140)) for k in (800,)}
        ns=sorted(n for n in ns if p<=14*n<=80*p and p*p>700*n)
        P=p*p
        for t in [F(1,5),F(3,5)]:
            a,b=sorted((R,endpoint(t,p)))
            S,V2=scaled_table(p,t,max(ns)*22,F(-7,3))
            def entry(i,j):
                if i==j:
                    return V2[i]*pow(i,-1,P)%P
                d=j*j-i*i
                if d%p:
                    return (2*p*(S[i]-S[j])*pow(d,-1,P))%P
                return (2*(S[i]-S[j])*pow(d//p,-1,P))%P
            for n in ns:
                I=sorted(shape(n))
                for parity in [0,1]:
                    def cut(k):
                        return (22 if (parity+k)%2 else 6)*n
                    width=min([(a if not parity else 1-b)*p]+
                              [abs(cut(k)-k*p) for k in range(STEPS+1)])
                    centers=range(1 if parity else 2,-(-width//1),2)
                    if not centers:
                        continue
                    K=[k for k in range(-STEPS,STEPS+1) if abs(k)*p<cut(k)]
                    assert K==[-k for k in K[::-1]]
                    groups=[]
                    y=None
                    for c in sorted({centers[0],centers[-1],centers[len(centers)//2]}):
                        G=[abs(c+k*p) for k in K]
                        assert c<width and sorted(G)==[i for i in I if (i*i-c*c)%p==0]
                        L=[[c*entry(i,j)%p for j in G] for i in G]
                        assert all((x+y0)%p==0 for r,w in zip(L,L[::-1]) for x,y0 in zip(r,w[::-1]))
                        if y is None:
                            L0=L
                            mid=len(K)//2
                            # Parametrize a symmetric vector by its first half
                            # and center, then solve only the independent rows.
                            eq=[[row[j]+row[-1-j] for j in range(mid)]+[row[mid]]
                                for row in L[:mid]]
                            left=null(eq,mid+1,p)[0]
                            y=left+left[:-1][::-1]
                            assert y==y[::-1]
                        assert L==L0 and all(sum(x*v for x,v in zip(r,y))%p==0 for r in L)
                        groups.append(G)
                        group_count+=1
                    for i,G in enumerate(groups):
                        for H in groups[:i+1]:
                            assert sum(x*y0*entry(s,z) for x,s in zip(y,G)
                                       for y0,z in zip(y,H))%P==0
                            pairs+=1
                    cases+=1
                    parities.add((a,parity))
                    largest=max(largest,len(K))
    assert len(parities)==4 and largest>=145
    print('  reflection families, sampled groups, pairings, max size',cases,group_count,pairs,largest)


if __name__=='__main__':
    for fn in [five,balanced,harmonics,rings,unit_orbits,local_blocks,boundary_examples,determinants,odd_supports,reflection]:
        print(fn.__name__,flush=True)
        fn()
    print('All exact certificates and finite stress tests passed.')
