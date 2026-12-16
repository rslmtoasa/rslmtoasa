"""Neutral cubic test motif and Madelung constants via unsplit Gaussian integration."""
import mpmath as m

def pair(d,half,L):
    # h active half offsets and open separation rho. d-dimensional cubic lattice.
    h=min(d,half)
    rho2=m.mpf(half-h)/4
    def f(t):
        if t < m.mpf('0.25') and not rho2:
            return -m.mpf(1) # exponentially small difference, bound below 1e-63
        q=m.exp(-t*t)
        if t < m.mpf('0.25'):
            return m.power(m.sqrt(m.pi)/t,d)*(-m.expm1(-t*t*rho2))-1
        th3=m.jtheta(3,0,q)
        return th3**d-1-th3**(d-h)*m.jtheta(2,0,q)**h*m.exp(-rho2*t*t)
    return 2/m.sqrt(m.pi)/L*m.quad(f,[0,.25,1,3,8,26])

def nacl():
    def f(t):
        if t < .125: return -1
        return m.jtheta(4,0,m.exp(-t*t))**3-1
    return -2/m.sqrt(m.pi)*m.quad(f,[0,.125,1,3,8,26])
for p in [23,38]:
    m.mp.dps=p
    print("decimal precision",p)
    for d in range(4):
        print("d",d,"phi+ (Ry)",m.nstr(2*pair(d,3,6),21))
        if d: print("constant",m.nstr(-pair(d,d,1)*m.sqrt(d)/2,21))
    print("NaCl",m.nstr(nacl(),21))
