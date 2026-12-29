"""Check the corrected energy identity as a Hermitian matrix equality."""
import sympy as s

def check(n,change=''):
    # Coefficients C,S here absorb positive angular weights.
    A,D,K,L,Q,P,r,j=s.symbols('A D k kprime Q P r j',real=True)
    C=s.symbols('C0:'+str(n),real=True)
    S=s.symbols('S0:'+str(n),real=True)
    R=s.symbols('R0:'+str(n),real=True)
    M=s.zeros(n+2)
    M[0,0]=-A
    M[0,1]=A
    M[1,0]=D
    M[1,1]=-D+sum(C)
    for i in range(n):
        M[1,i+2]=-C[i]
        M[i+2,1]=Q*S[i]/R[i]
        M[i+2,i+2]=-M[i+2,1]-r-s.I*j
    if change=='loss':M[2,2]+=2*r
    if change=='phase':M[2,2]-=j
    if change=='feedback':M[1,2]=C[0]
    # Direct differentiation of the metric, retaining the full off-diagonal block.
    p=A*P-D*Q
    q=-p+Q*(sum(S)-sum(C))
    B=s.diag(P,Q,*[-x for x in R])
    dB=s.diag(p,q,*[Q*(C[i]-S[i]) for i in range(n)])
    Z=s.eye(n+2).row(1)-s.eye(n+2).row(0)
    if change!='correction':B-=K*Q*Z.T*Z
    dB-=(K*q+L*Q)*Z.T*Z
    lhs=M.H*B+B*M+dB
    # Use -m'/m=A*P/Q-sum(S).
    coeff=(K-1)*(D+A*P/Q-sum(S))+2*K*A-sum(S)-L+K*sum(C)
    rhs=s.diag(0,0,*[2*r*x for x in R])
    for i in range(n):
        v=s.eye(n+2).row(1)-s.eye(n+2).row(2+i)
        row=v-K*C[i]/(C[i]+S[i])*Z
        rhs+=Q*(C[i]+S[i])*row.T*row
        coeff-=K**2*C[i]**2/(C[i]+S[i])
    rhs+=Q*coeff*Z.T*Z
    return all(s.cancel(s.expand(e))==0 for e in lhs-rhs)

if __name__=='__main__':
    for n in [1,2,3]:
        if not check(n):raise ArithmeticError(n)
    for error in ['loss','phase','feedback','correction']:
        if check(2,error):raise ArithmeticError(error)
    print('Hermitian identity holds for 1, 2, 3 symbolic streams. Four corruptions rejected.')
