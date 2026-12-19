"""Independent checks of scalar bookkeeping. The general proof is in RESULT.md."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement

getcontext().prec=64
ONE=D(1)
TWO=D(2)

def require(cond):
    if not cond: raise ArithmeticError('audit failed')

def constants():
    # Log 2 = 2*atanh(1/3) lies between its first summand and
    # the geometric upper bound obtained by dropping all denominators.
    lo=F(2,3)
    hi=lo/(1-F(1,9))
    require(hi==F(3,4) and lo/2>=F(1,3))
    # Bounds used for 0<a<=1/128, with a/3<=delta<=a*log(2).
    require(120*lo/16>=5 and 4*hi+1<=4)
    require(1-hi/128>=F(3,4) and 8>8*hi)
    require(127*lo>=4*hi and 27*lo>=2*hi)
    eta=F(1,4096)
    q=F(1,2**104)
    require(q/(1-q)<eta/6)
    require(3*lo-1>=1 and 4*lo/2>1)
    require(1-eta-128*eta>F(1,2))
    require(4*eta*hi/2<F(3,8))
    # The centering limit at a=1 for the coefficient in (9).
    require(F(2,1)/(1*(1+1))==1)
    print('Exact scalar margins passed')

def count():
    # Binary laws suffice to span a finite support with fixed mean.
    cases=0
    for i,j in combinations_with_replacement(range(10),2):
        for l in range(17):
            w=F(l,16)
            m=w*i+(1-w)*j
            h=(m%1)*(1-m%1)
            lhs=m*m-w*i*(i-1)-(1-w)*j*(j-1)
            require(lhs<=m-h)
            if j==i+1: require(lhs==m-h)
            cases+=1
    print('Exact occupancy cases',cases)

def transfer():
    # These are high-precision diagnostics, not an interval certificate.
    for n in [128,151,512,1024,10**6]:
        a=ONE/n
        t=TWO**(-a)
        A=TWO**(128*a)
        B=TWO**(-4*a)
        delta=1-t
        def G(x):
            u=x%ONE
            return x-u*(1-u)
        def H(x):
            u=x%ONE
            v=1-u
            return x+min(A*u**(1+a)-u-4*delta*u*u, v-B*v**(1+a))
        R={D(i)/256 for i in range(257)}
        for k in [10,16,24,32,64,96,128,142,154]:
            u=TWO**(-k)
            R.update([u,ONE-u])
        # Sums lie on a common grid when the inputs share a denominator.
        # Additional non-grid tests straddle integer and branch transitions.
        pairs=list(combinations_with_replacement(sorted(D(i)/256 for i in range(257)),2))
        pairs.extend((x,y) for x in R if (x*256)%1 for y in sorted(R)[::9])
        cache={x:H(x) for x in sorted(R|{x+y for x,y in pairs})}
        for m,val in cache.items():
            require(-D('1e-58')<=val<=A*m**(1+a)+D('1e-58'))
        gap=min(cache[x]+cache[y]-t*cache[x+y]-delta*G(x+y) for x,y in pairs)
        require(gap>-D('1e-58'))
        print('a=1/%d, transfer pairs %d, smallest computed residual %.2e'%(n,len(pairs),gap))

def telescoping():
    # Arbitrary nested masses with splits across 1 and 2. Check the bookkeeping
    # for a non-unit initial volume and nonzero top term exactly.
    t=F(7,8)
    levels=[[F(19,4)]]
    for k in range(6):
        levels.append([m*f for i,m in enumerate(levels[-1])
                       for f in [F(i%5+1,6),1-F(i%5+1,6)]])
    H=lambda x:x*x+x/3
    weights=[F(2,3)*t**(-k) for k in range(len(levels))]
    values=[sum(H(x) for x in row) for row in levels]
    lhs=sum(weights[k]*(values[k+1]-t*values[k]) for k in range(len(levels)-1))
    require(lhs==t*(weights[-1]*values[-1]-weights[0]*values[0]))
    print('Exact telescoping passed')

if __name__=='__main__':
    constants()
    count()
    telescoping()
    transfer()
