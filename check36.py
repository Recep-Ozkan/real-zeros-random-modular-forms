"""Python 3, numpy and scipy. Run python check36.py. Floating point checks only."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyval
from scipy.special import gammaincc, gamma
from scipy.integrate import quad

def matrix(N,order):
    def mul(a,b):
        return np.convolve(a,b)[:N+1]
    def E(k,s):
        return np.array([1]+[s*sum(d**(k-1) for d in range(1,m+1) if m%d==0)
                              for m in range(1,N+1)],dtype=object)
    e,f=E(4,240),E(6,-504)
    g=mul(mul(e,e),e)
    delta=(g-mul(f,f))//1728
    a=np.array([mul(mul(delta,delta),delta),mul(mul(delta,delta),g),
                mul(delta,mul(g,g))],float)/np.array([1,1728,1728**2])[:,None]
    r=4*np.pi*np.arange(1,N+1)
    G=(a[:,1:]*(gamma(35)*gammaincc(35,r)/r**35))@a[:,1:].T
    t,w=leggauss(order)
    x=(1+t[:,None])/4
    lo=np.sqrt(1-x*x)
    y=lo+(1-lo)*(t+1)/2
    vals=polyval(np.exp(2j*np.pi*x-2*np.pi*y),a.T)
    wt=w[:,None]*w*(1-lo)*y**34/4
    G+=np.einsum('ijk,ljk,jk->il',vals,vals.conj(),wt).real
    return 1e18*G

def integrate(f,a,b):
    return quad(f,a,b,epsabs=1e-12,epsrel=1e-12)[0]
def run(N,order):
    G=matrix(N,order)
    B=np.linalg.cholesky(np.linalg.inv(G))
    def speed(t,reverse=False):
        p=np.array([1.,t,t*t])
        v=np.array([0.,1.,2*t])
        if reverse:
            p,v=p[::-1],v[::-1]
        a,b=p@B,v@B
        return np.linalg.norm(np.cross(a,b))/(np.pi*(a@a))
    rev=lambda t:speed(t,True)
    arcs=[integrate(rev,0,1),integrate(rev,-1,0)+integrate(speed,-1,0),integrate(speed,0,1)]
    neg,l,h=np.linalg.eigvalsh(B.T@np.array([[0,0,-2],[0,1,0],[-2,0,0]])@B)
    def angular(phi):
        a=l*np.cos(phi)**2+h*np.sin(phi)**2
        return np.sqrt(a/(a-neg))
    disc=4/np.pi*integrate(angular,0,np.pi/2)
    print(N,order,G,arcs,sum(arcs),disc,sep='\n')
    assert abs(sum(arcs)-disc)<1e-10
    return arcs
if __name__=='__main__':
    np.set_printoptions(precision=12)
    np.testing.assert_allclose(run(18,48),run(32,96),atol=1e-11,rtol=0)
