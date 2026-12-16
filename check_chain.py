"""Exact tests for the chain formulas. Python 3.10+ and SymPy."""
import sympy as s
from collections import Counter
from itertools import product

q,a,b,c,d = s.symbols('q a b c d')
def check(ok,label):
    if not ok:
        raise RuntimeError(label)

def layer(q,a,b,c,d):
    u=a+b+c+d
    x=a*d+b*c
    r=a*b+c*d
    t=a*c+b*d
    v=a*b*c+a*b*d+a*c*d+b*c*d+a*b*c*d
    M=s.Matrix([[q*q+q*u+t+x, q*r+v],[q+u+t, r+x+v]])
    return M,x,(q+u)*v-(t+x)*r

def check_layer():
    M,x,H=layer(q,a,b,c,d)
    # Independently generate all 16 states for both initial connectivities.
    enumerated=s.zeros(2)
    for wired in (0,1):
        for bits in product([0,1],repeat=4):
            labels="0023" if wired else "0123"
            weight=1
            for j,on in enumerate(bits):
                if on:
                    labels=labels.replace(labels[j//2],labels[2+j%2])
                    weight*=(a,b,c,d)[j]
            closed=len(set(labels)-set(labels[2:]))
            enumerated[wired,int(labels[2]==labels[3])]+=q**closed*weight
    check((enumerated-M).applyfunc(s.expand)==s.zeros(2),"layer entries")
    W=x*sum(M[0,:])
    det=M.det()
    check(s.expand(W-det-(1-q)*H)==0,"difference")
    check(s.expand(sum(M[1,:])-sum(M[0,:])-(1-q)*(q+a+b+c+d+a*b+c*d))==0,"row sum")
    for name,expr in (("A",H),("W+det",W+det)):
        coeff=s.Poly(expr,q,a,b,c,d).coeffs()
        check(min(coeff)>0,name)
        print(name, len(coeff), "positive monomials")
    check(s.expand(det).coeff(a*b*c*d)==q*q+3*q-2,"det full coefficient")
    u=a+b+c+d
    r=a*b+c*d
    t=a*c+b*d
    v=a*b*c+a*b*d+a*c*d+b*c*d+a*b*c*d
    check(s.expand(H-(q*v+u*a*b*c*d+4*a*b*c*d+a*a*c*d+a*b*c*c+a*b*d*d+b*b*c*d))==0,"A expansion")
    check(s.expand(det-q*q*(x+v)-q*(u*(x+v)-r*t-v)-(a*d-b*c)**2
                   -(a*d)**2*(b+c+b*c)-(b*c)**2*(a+d+a*d))==0,"det expansion")
    print("PASS: transfer table, row and determinant identities")

def edges(m):
    return [(2*i+j,2*i+2+k) for i in range(m) for j in range(2) for k in range(2)]

def states(n,E,weights):
    # Rebuild components directly. No use of the transfer matrices here.
    def walk(i,lab,k,w):
        if i==len(E):
            f=lab[0]==lab[1]
            h=lab[-2]==lab[-1]
            cross=not f and set(lab[:2])==set(lab[-2:])
            yield k,f,h,cross,w
            return
        yield from walk(i+1,lab,k,w)
        j,l=E[i]
        x,y=lab[j],lab[l]
        yield from walk(i+1,lab.replace(x,y),k-int(x!=y),w*weights[i])
    yield from walk(0,''.join(map(chr,range(n))),n,1)

def check_full(m):
    E=edges(m)
    rows=list(states(2*m+2,E,[1]*len(E)))
    counts=Counter()
    for (k,f,h,_,_),(l,_,g,_,_) in zip(rows,reversed(rows)):
        counts[k+l]+=int(f)*(int(h)-int(g))
    polynomial=sum(v*q**i for i,v in counts.items())
    check(s.expand((q-1)*polynomial-q**4*((q**2+3*q-2)**m-2**m))==0,"full polynomial")
    print("m =",m,"ordered subsets =",len(rows),"C =",polynomial)

def check_weighted(m):
    E=edges(m)+[(2*i,2*i+1) for i in range(m+1)]
    w=[(i*7+2)%19+1 for i in range(len(E))]
    sums=[Counter() for _ in range(5)]
    for k,f,h,cross,wt in states(2*m+2,E,w):
        for j,t in enumerate([1,f,h,f and h,cross]):
            if t:
                sums[j][k]+=wt
    Z,F,H,FH,X=[sum(v*q**k for k,v in row.items()) for row in sums]
    D=s.expand(Z*FH-F*H)
    def rung(y):
        return s.Matrix([[1,y],[0,1+y]])
    P=rung(w[4*m])
    path=1
    for i in range(m):
        M,x,_=layer(q,*w[4*i:4*i+4])
        P=(P*M*rung(w[4*m+i+1])).applyfunc(s.expand)
        path*=x
    check(s.expand(Z-q*q*P[0,0]-q*P[0,1])==0,"Z")
    check(s.expand(X-q*q*path)==0,"cross weight")
    check(s.expand((1-q)*D-X*Z+q**4*P.det())==0,"D")
    check(s.expand(D).subs(q,1)>0,"limit at one")
    print("PASS: unequal activities and rungs, m =",m,"subsets =",2**len(E))

if __name__=="__main__":
    check_layer()
    for i in range(1,6):
        check_full(i)
    for i in range(1,4):
        check_weighted(i)
