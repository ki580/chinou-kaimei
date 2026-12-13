"""Certified upper sums for the integral in Chapter 444. python-flint 0.9.0."""
from flint import arb, ctx

ctx.prec = 100
one = arb(1)
peak = (-one).exp()

def make_grid(n):
    a = [arb(2)**(arb(j) / n) for j in range(-7*n, 8*n+1)]
    z = [one - (-u).exp() for u in a]
    x = [w/u for w,u in zip(z,a)]
    c = [(s-t)*w for s,t,w in zip(x, x[1:], z[1:])]
    tail = x[-1]*peak + (one-x[0])*z[0]*peak
    return a,z,c,tail

def certify(n,goal):
    a,z,c,tail = make_grid(n)
    cells=0
    biggest=arb(0)
    def profile(t):
        return [(one-(-u*t).exp())/w for u,w in zip(a,z)]
    def verify(t0,t1,L,R,dep):
        nonlocal cells,biggest
        total = tail
        for w,u,v in zip(c,L,R[1:]):
            # f(s)=-s log(s) has its unique maximum at exp(-1).
            if u > peak:
                h = -u*u.log()
            elif v < peak:
                h = -v*v.log()
            else:
                h = peak
            total += w*h
        if total < goal:
            biggest=biggest.max(total)
            cells+=1
            return True
        if dep==0:
            return False
        mid=(t0+t1)/2
        M=profile(mid)
        return verify(t0,mid,L,M,dep-1) and verify(mid,t1,M,R,dep-1)
    ok=verify(one-1,one,profile(one-1),profile(one),18)
    print('n',n,'a_cells',len(c),'t_cells',cells,'certified',ok,'largest_upper_sum',biggest)
    return ok

if __name__=='__main__':
    goal=arb(209)/1000
    assert (1-arb.const_euler())/2>goal+arb(2)/1000
    assert certify(128,goal)
