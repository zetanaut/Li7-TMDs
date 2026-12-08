import sympy as S, time
I=S.I; rt=S.sqrt(2); M,X,x,p,lx,ly,s=S.symbols('M X x p lx ly s',real=True,nonzero=True)
Z=S.zeros(2); eye=S.eye(4);sig=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-I],[I,0]]),S.diag(1,-1)]
g=[S.diag(1,1,-1,-1)]+[Z.row_join(q).col_join((-q).row_join(Z)) for q in sig];gp=(g[0]+g[3])/rt;g5=I*g[0]*g[1]*g[2]*g[3]
def slash(a,b,c,d):return ((g[0]-g[3])*a+(g[0]+g[3])*b)/rt-g[1]*c-g[2]*d
P=slash(1,M*M/2,0,0); R=slash(s,(X*X+p*p)/(2*s),-p,0); R2=slash(s,(X*X+(p+lx)**2+ly**2)/(2*s),-p-lx,-ly);l=R-R2
V=[g[1]-gp*p/x,g[2]]; U=[g[1]-gp*(p+lx)/x,g[2]-gp*ly/x];
for name, C in [('dirac',gp),('pauli',-(gp*l-l*gp)/(4*M))]:
 central=((R+X*eye)*C*(R2+X*eye)).applyfunc(S.expand)
 for b,spin in [('x',-g[1]),('y',-g[2]),('z',slash(1/M,-M/2,0,0))]:
  ini=(P+M*eye)*g5*spin
  for i,j in [(0,0),(1,1),(0,1)]:
   t=(S.trace(ini*V[j]*central*U[i])+S.trace(ini*V[i]*central*U[j]))/2
   t=S.factor(S.expand(t).as_real_imag()[1].subs(s,1-x));t=S.factor(t)
   print(name,b,i,j,t,flush=True)
