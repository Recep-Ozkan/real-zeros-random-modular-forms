"""Rigorous enclosures for the weight-36 example. Python 3.10+, python-flint 0.9.0.
Run: python certify36.py (no external data, no floating-point input).
Keep the checks enabled. A failure or a non-finite ball is not a certificate.
"""
from flint import arb, arb_mat, ctx
from math import factorial, comb
import sys

def require(ok):
    if not ok:
        raise ArithmeticError("Enclosure check failed")

def fourier(N):
    def mul(a,b):
        return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N+1)]
    def E(s,c):
        return [1]+[c*sum(d**s for d in range(1,j+1) if j%d==0) for j in range(1,N+1)]
    e,f=E(3,240),E(5,-504)
    g,h=mul(e,mul(e,e)),mul(f,f)
    require(all((i-j)%1728==0 for i,j in zip(g,h)))
    d=[(i-j)//1728 for i,j in zip(g,h)]
    a=[mul(d,mul(d,d)),mul(g,mul(d,d)),mul(d,mul(g,g))]
    return [[arb(x)/1728**m for x in a[m]] for m in range(3)],d,g

def gram(N,order):
    pi=arb.pi()
    a,delta,g=fourier(N)
    R=arb(1)/8
    # Eulerian polynomials give sum r^4 R^r and sum r^6 R^r.
    E=1+240*R*(1+11*R+11*R**2+R**3)/(1-R)**5
    F=1+504*R*(1+57*R+302*R**2+302*R**3+57*R**4+R**5)/(1-R)**7
    D=(E**3+F**2)/1728
    M=[D**(3-m)*(E**3/1728)**m for m in range(3)]
    trunc=2/R**2*((-pi*arb(3).sqrt()).exp()/R)**N*factorial(34)/(4*pi)**35
    # For |z-center|<=1/4, |center|<=1/2: |sqrt(1-z^2)|<=5/4,
    # Re sqrt(1-z^2)-|Im z| >= sqrt(7)/4 - 1/4 > 2/5.
    # Bound the shifted integral by (5/4+t)^34 <= 2^34*((5/4)^34+t^34).
    cmin=4*pi
    K=2**34*((arb(5)/4)**34/cmin+factorial(34)/cmin**35)
    weighted=[sum(abs(row[r])*(-4*pi*r/5).exp() for r in range(1,N+1)) for row in a]
    # Positive Gauss weights, exact degree 2*order-1. Taylor remainder on
    # each of 16 equal panels has geometric ratio (1/32)/(1/4)=1/8.
    rem=2*K*(arb(1)/8)**(2*order)/(1-arb(1)/8)
    # Sum kernels on the positive half, doubling by evenness.
    ker=[[arb(0) for s in range(r+1)] for r in range(N+1)]
    c=[2*pi*j for j in range(2*N+1)]
    denom=[x**35 for x in c]
    for i in range(order):
        t,w=arb.legendre_p_root(order,i,weight=True)
        for j in range(8):
            x=(2*j+1+t)/32
            b=(1-x*x).sqrt()
            J=[None,None]+[(c[h]*b).gamma_upper(35)/denom[h] for h in range(2,2*N+1)]
            co=[(c[h]*x).cos()*w/16 for h in range(N)]
            for r in range(1,N+1):
                for s in range(1,r+1):
                    ker[r][s]+=J[r+s]*co[r-s]
    G=arb_mat(3,3)
    for l in range(3):
        for m in range(l,3):
            val=sum(a[l][r]*a[m][s]*ker[max(r,s)][min(r,s)]
                    for r in range(1,N+1) for s in range(1,N+1))
            err=trunc*M[l]*M[m]+rem*weighted[l]*weighted[m]
            G[l,m]=G[m,l]=10**18*(val+arb(0,err.upper()))
    print("10^18 G",G,sep="\n",flush=True)
    require(G[0,0]>0 and G[0,0]*G[1,1]-G[0,1]**2>0 and G.det()>0)
    return G.inv(),delta,g,D,E

def poly(a,x):
    y=0
    for t in reversed(a):
        y=x*y+t
    return y

def density(H,rev):
    # A=p^T H p and D=A*C-B^2 in each chart.
    idx=[2,1,0] if rev else [0,1,2]
    A,B,C=[arb(0)]*5,[arb(0)]*4,[arb(0)]*3
    for i in range(3):
        for j in range(3):
            h=H[idx[i],idx[j]]
            A[i+j]+=h
            if j: B[i+j-1]+=j*h
            if i*j: C[i+j-2]+=i*j*h
    D=[arb(0)]*7
    for i,a in enumerate(A):
        for j,c in enumerate(C): D[i+j]+=a*c
    for i,a in enumerate(B):
        for j,b in enumerate(B): D[i+j]-=a*b
    require(0 in D[6] and 0 in D[5])
    # Degree at most four by cancellation for p=(1,t,t^2).
    return A,D[:5]

def gauss_integrator():
    # Complex disk of radius 2h around midpoint for each panel of half-length h.
    # The polynomial test excludes zeros, so sqrt(D) has an analytic branch.
    rule=[arb.legendre_p_root(32,i,weight=True) for i in range(32)]
    def disc(a,t,h):
        return sum(abs(sum(comb(j,i)*a[j]*t**(j-i) for j in range(i,5))) *
                   (2*h)**i for i in range(1,5))
    def integrate(pair,l,r,depth=0):
        require(depth<50)
        A,D=pair
        if depth==0:
            l,r=arb(l),arb(r)
        t,h=(l+r)/2,(r-l)/2
        require(h>0)
        a,d=poly(A,t),poly(D,t)
        da,dd=disc(A,t,h),disc(D,t,h)
        if not (a>2*da and d>2*dd):
            return integrate(pair,l,t,depth+1)+integrate(pair,t,r,depth+1)
        bound=(d+dd).sqrt()/(a-da)
        err=4*h*bound*arb(2)**-63
        value=h*sum(w*poly(D,t+h*z).sqrt()/poly(A,t+h*z) for z,w in rule)
        return (value+arb(0,err.upper()))/arb.pi()
    return integrate

def bernstein(pair,bits=12):
    # Degree-four Bernstein enclosure on a uniform dyadic partition.
    h=arb(2)/2**bits
    def bounds(a,t):
        xi=[h**r*sum(comb(j,r)*a[j]*t**(j-r) for j in range(r,5)) for r in range(5)]
        b=[sum(comb(i,r)*xi[r]/comb(4,r) for r in range(i+1)) for i in range(5)]
        lo=min(x.lower() for x in b)
        hi=max(x.upper() for x in b)
        require(lo>0)
        return lo,hi
    L=U=arb(0)
    for i in range(2**bits):
        a,b=bounds(pair[0],-1+i*h)
        c,d=bounds(pair[1],-1+i*h)
        L+=c.sqrt()/b
        U+=d.sqrt()/a
    return h*L/arb.pi(),h*U/arb.pi()

def main():
    ctx.prec=256
    integral=gauss_integrator()
    N,order=(56,44) if '--repeat' in sys.argv else (52,40)
    H,delta,g,dm,em=gram(N,order)
    p,r=density(H,False),density(H,True)
    # For tighter Bernstein bounds near t=0 on the reciprocal chart,
    # the grid may need refinement if the chosen basis changes.
    lo,hi=zip(*(bernstein(pair) for pair in [p,r]))
    print('Bernstein lower, upper:',sum(lo),sum(hi),flush=True)
    require(sum(lo)>arb('1.8759') and sum(hi)<arb('1.9127'))
    arcs=[integral(r,0,1),integral(r,-1,0)+integral(p,-1,0),integral(p,0,1)]
    total=sum(arcs)
    print('Arcs:',arcs,'\nTotal:',total,flush=True)
    require(sum(lo)<total and total<sum(hi))
    require(arb('1.89426429173')<total and total<arb('1.89426429175'))
    lead=1728*r[1][0].sqrt()/r[0][0]/arb.pi()
    print('Y, leading term, T+, T-, ratios to leading term')
    for y in [2,3,4]:
        Q=(-2*arb.pi()*y).exp()
        tails=[]
        for q in [Q,-Q]:
            # t=1728/j, with rigorous tails from the same weighted majorants.
            def series(a,M):
                return poly(a,q)+arb(0,(M*(8*Q)**(N+1)).upper())
            t=1728*series(delta,dm)/series(g,em**3)
            require(abs(t)<1)
            tails.append(integral(r,0,t) if q>0 else integral(r,t,0))
        print(y,lead*Q,*tails,*[v/(lead*Q) for v in tails])
if __name__=='__main__':
    main()
