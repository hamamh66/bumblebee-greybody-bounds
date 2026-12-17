# H. Hamam
from math import pi, exp, expm1, cosh, sinh, sqrt, fsum, log
def simpson(f,a,b,n):
    assert n>0 and n%2==0
    h=(b-a)/n
    return h/3*fsum((1 if i in (0,n) else 4 if i%2 else 2)*f(a+h*i) for i in range(n+1))
def sech2(z):
    q=exp(-2*abs(z))
    return 4*q/(1+q)**2
for z in (0.2,1,3):
    B=sech2(z)
    assert abs(1/B**2/cosh(z)**4-1)<1e-13
    print("argument, B, ratio of inverse rates (two factors / one)",z,B,1/B)
# Unit transmission through floor(b*w)-1, zero above it. M=1.
b=3*sqrt(3)
for w in (10,100,1000):
    print("w, l=2 area, summed step area, geometric area",w,5*pi/w**2,pi*int(b*w)**2/w**2,27*pi)

published=[6.99741e44,1.07746e22,3.53593e14,8.45709e10,6.86692e8,6.86692e8,4.98308e6,1.93762e6,1.40503e6,1.33343e6]
freq=[.1,.2,.3,.4,.5,.6,.7,.8,.9,.99]
def integrand(m,w,c=.1):
    z=1/(4*m*w)
    return 2048*pi**4*m**4*w**2/5*((1+4*c)*(cosh(9*z)+1)-c*z*sinh(9*z))
def reciprocal(w,n):
    h=4.5/n
    def term(u):
        return 2048*pi**4*w**2/(5*u**6)*(2.8*cosh(9*u/(8*w))**2-u/(40*w)*sinh(9*u/(4*w)))
    return h*fsum(term(.5+h*(i+.5)) for i in range(n))
rows=[]
print("w      published    integral      ratio")
for w,p in zip(freq,published):
    t=simpson(lambda m:integrand(m,w),.2,2,100000)
    t2=reciprocal(w,100000)
    assert abs(t2/t-1)<1e-7
    rows.append((w,p,t,p/t))
    print(f"{w:.2f}   {p:.5e}  {t:.5e}   {p/t:.8g}")
assert [w for w,p,t,r in rows if format(t,'.6g')!=format(p,'.6g')]==[.6]
for n in [10000,40000,100000]:
    print(n,simpson(lambda m:integrand(m,.6),.2,2,n))
# Independent first derivative of the unexpanded expression at chi=0
for m,w in [(.2,.1),(.8,.6),(2,.99)]:
    def raw(c):
        return 4096*pi**4*m**4*w**2/5*cosh((9+8*c)/(8*m*w*(1+c)))**2/(1-c)**4
    h=1e-6
    assert abs((raw(0)+.1*(raw(h)-raw(-h))/(2*h))/integrand(m,w)-1)<1e-7

r=exp(-4*sqrt(.8*pi))
def tail(L):
    return 120*r**L*((2*L+1)/(1-r)+2*r/(1-r)**2)
upper=600*exp(-2*sqrt(.8*18*pi))+tail(3)
lower=sum(3*(k+1)/expm1(k+1)*sech2(4.4*pi/k) for k in [5,6])
lower0=sum((k+1)/expm1(k+1)*sech2(pi/k) for k in range(2,8))
lowerpsi=sum(2*(k+1)/(exp(k+1)+1)*sech2(2.2*pi/k) for k in range(3,8))
print("scalar l=0, spinor j=1/2, vector l=1 lower bounds:",lower0,lowerpsi,lower)
print("tensor upper, tail from ell=3",upper,tail(3))
assert lower>.00145 and lower0>.090 and lowerpsi>.026 and upper<.00087
print("tail from ell=9",tail(9),"frequency tail (at most 90 states)",90*81*exp(-80)/(1-exp(-80)))

def sector(s,c):
    q=1+c
    if s=="S": return [(pi*(2*q*l*(l+1)+1),2*l+1,1) for l in range(0,9)]
    if s=="V": return [(2*pi*q*l*(l+1),2*l+1,1) for l in range(1,9)]
    if s=="T": return [(pi*(2*q*l*(l+1)-4*q+1),2*l+1,1) for l in range(2,9)]
    return [(pi*q*(2*j+1)**2/2,2*j+1,-1) for j in [k+.5 for k in range(9)]]
def mode(A,w,sign,n=4000,loggrid=False):
    # sign=+1: Bose factor x/(e^x-1); sign=-1: Fermi factor x/(e^x+1)
    def f(x):
        if not x: return 0.
        th=x/expm1(x) if sign==1 else x/(exp(x)+1)
        return w*th*sech2(A/x)
    if loggrid:
        return simpson(lambda y:exp(y)*f(exp(y)),log(.01),log(80),n)
    return simpson(f,0,80,n)
selected={"T":0,"V":1,"S":2,"P":2}   # index of l=2 (bosons) and j=5/2 (spinor)
data=[]
for c in [0,.05,.1]:
    row=[c]
    for s in ["T","V","S","P"]:
        m=[mode(*t) for t in sector(s,c)]
        J=fsum(mode(*t,8000,True) for t in sector(s,c))
        assert abs(fsum(m)/J-1)<1e-9
        row+=[m[selected[s]],fsum(m)]
    T2,T,V2,V,S2,S,P52,P=row[1:]
    assert T2>V2>S2>P52          # selected modes: hierarchy of Fig. 21
    assert S>P>V>T               # totals: tensor moves from first to last
    row.append(V/T); data.append(row)
    print("chi",c," selected T,V,S,Psi:",*(f"{u:.6g}" for u in (T2,V2,S2,P52)),
          " totals T,V,S,Psi:",*(f"{u:.6g}" for u in (T,V,S,P)), " V/T:",f"{V/T:.4g}")
# Section 8.5: radiation constant and linearised temperature
print("Surface and capture lifetime factors:",60/pi**2,15/pi**2, " (1-0.1)^-4 / (1+0.1)^4 =",(0.9**-4)/(1.1**4))
# Enclose the totals uniformly via monotonicity in q and endpoint rectangles.
# f and g are decreasing above x=2. Below 2 use f <= 1, g <= x/2
# or tighter independent numerator/denominator bounds for g.
def rectangles(s,c,N=800):
    h=80/N
    lo=hi=0.
    terms=sector(s,c)
    for i in range(N):
        a,b=i*h,(i+1)*h
        if s=="P":
            low,high=a/(exp(b)+1),b/(exp(a)+1)
        else:
            low,high=b/expm1(b),a/expm1(a) if a else 1.
        lo+=h*low*fsum(w*sech2(A/a) for A,w,_ in terms) if a else 0.
        hi+=h*high*fsum(w*sech2(A/b) for A,w,_ in terms)
    return lo,hi+tail(9)+90*81*exp(-80)/(1-exp(-80))
ranges={}
for s in "SPVT":
    ranges[s]=rectangles(s,.1)[0],rectangles(s,0)[1]
    print(s, "rectangle estimates", *ranges[s])
for a,b in zip("SPV","PVT"):
    assert ranges[a][0]>ranges[b][1]
print("All checks passed.")
