"""Exact coefficient and scalar checks. The all-orders arguments are in the paper."""
import sympy as s
Q=s.Rational
def need(x):
    if not x:raise ArithmeticError(x)
x=s.symbols('x',positive=True)
density=Q(15,16)*x**2*(2-x)**2
for factor,want in [(1,1),(1/x,Q(5,4)),((1-x)/s.sqrt(x),16*s.sqrt(2)/231)]:
    need(s.simplify(s.integrate(density*factor,(x,0,2))-want)==0)
# pi < 22/7, log(2) > first two terms of twice atanh(1/3).
need(16**2*2*Q(22,7)*25<231**2)
need(Q(5,16)*(1-2*(Q(1,3)+Q(1,81)))<Q(1,10))
# Upper bound for e with a geometric tail after index 8.
E=sum(1/s.factorial(j) for j in range(9))+Q(10,9)/s.factorial(9)
need(2/E**2>Q(27,100))
need(Q(1,4)*E/Q(18,10)<Q(2,5))
need((Q(5,16)/Q(9,10)/Q(27,100))**2*Q(2,3)<Q(11,10)**2)
need(Q(21,16)*Q(11,10)<Q(3,2))
for b,err in [(Q(1,2)-x/10,x/5),(Q(2,5),Q(1,4))]:
    # x=sqrt(t).
    gap=s.expand(b-b**2+2*x**2*b-(1+err)/4-x*s.diff(b,x)/2)
    if err==x/5:need(gap==Q(99,100)*x**2-x**3/5)
    else:need(gap.subs(x,1)>0 and s.diff(gap,x).is_positive)
    print('barrier lower bound',gap)
def moment(n):return Q(15,(2*n+1)*(2*n+3)*(2*n+5))
for c in [Q(1,4),Q(1,5),Q(1,50)]:
    b=[1]
    for n in range(1,65):
        old=sum(moment(n-j)*b[j]/(2*j+1) for j in range(1,n))
        val=(b[-1]-c*old/(2*n))/(1+c/(2*n*(2*n+1)))
        need(Q(9,10)<val<=b[-1])
        b.append(val)
    # Check raw Taylor coefficients by integrating monomials directly.
    for n in range(1,9):
        conv=0
        for j in range(1,n+1):
            r=n-j
            term=(1-x)**(2*r)*x**(2*j-1)
            conv+=moment(r)*2*j*b[j]*s.integrate(term,(x,0,1))/(s.factorial(2*r)*s.factorial(2*j+1))
        need(2*n*b[n]/s.factorial(2*n)-b[n-1]/s.factorial(2*n-1)+c*conv==0)
    print('c',c,'b_64',s.N(b[-1],16))
print('Angular integrals, barrier, constants, recurrence and raw convolution passed.')
