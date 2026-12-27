
import numpy as np, sys
from math import factorial as f
from scipy.integrate import cumulative_simpson
from scipy.optimize import minimize
from scipy.special import eval_genlaguerre
HA=27.211386
def tj(a,b,c):  # (a b c;000)^2
    J=a+b+c
    if J%2 or c<abs(a-b) or c>a+b: return 0.
    g=J//2; return f(J-2*a)*f(J-2*b)*f(J-2*c)/f(J+1)*(f(g)/(f(g-a)*f(g-b)*f(g-c)))**2
def dev(l,q):   # 基態譜項相對組態平均: {k: 係數}
    if l==1: return {2:[0,0,-3,-9,-3,0,0][q]/25}
    if l==2:
        eB=[0,0,-8,-15,-21,-35,-35,-43,-50,-56,-70][q]; eC=[0]*6+[7,14,21,28,35]; eC=eC[q]
        n2=q*(q-1)/2; dB=eB+14/9*n2; dC=eC-7/9*n2     # B=F2-5F4, C=35F4
        return {2:dB/49,4:(-5*dB+35*dC)/441}
    return {}
def cum(y,h):   # 四階累積積分
    d=np.zeros_like(y); d[1:-2]=h*(13*(y[1:-2]+y[2:-1])-(y[:-3]+y[3:]))/24; d[0]=h*(y[0]+y[1])/2; d[-2]=h*(y[-2]+y[-1])/2
    o=np.zeros_like(y); o[1:]=np.cumsum(d[:-1],axis=0); return o
class Atom:
    def __init__(s,Z,occ,n=1800,rmax=90.):
        s.Z=Z; s.occ=[o for o in occ if o[2]>0]; s.x=np.linspace(np.log(1e-8/Z),np.log(rmax),n); s.r=np.exp(s.x); s.dx=s.x[1]-s.x[0]
        w=np.ones(n)*s.dx; w[0]=w[-1]=s.dx/2; s.w=w*s.r
    def U(s,rho,k):
        r=s.r if rho.ndim==1 else s.r[:,None]
        a=cum(rho*r**(k+1),s.dx); b=cum(rho*r**(-k),s.dx)
        return a/r**(k+1)+(b[-1]-b)*r**k
    def T(s,P,l,D=None):
        r=s.r[:,None]; d=D if D is not None else np.gradient(P,s.dx,axis=0,edge_order=2)/r
        return .5*(d.T@(s.w[:,None]*d))+P.T@((s.w*(l*(l+1)/2/s.r**2-s.Z/s.r))[:,None]*P)
    def energy(s,P,I):
        E=0; o=s.occ
        for a,(n,l,q) in enumerate(o):
            E+=q*I[a]; ra=P[a]**2; U0=s.U(ra,0); E+=q*(q-1)/2*(s.w@(ra*U0)); d=dev(l,q)
            for k in range(2,2*l+1,2):
                c=-q*(q-1)/2*(2*l+1)/(4*l+1)*tj(l,k,l)+d.get(k,0); E+=c*(s.w@(ra*s.U(ra,k)))
            for b in range(a):
                _,m,p=o[b]; E+=q*p*(s.w@(P[b]**2*U0)); rr=P[a]*P[b]
                for k in range(abs(l-m),l+m+1,2): E-=q*p*.5*tj(l,k,m)*(s.w@(rr*s.U(rr,k)))
        return E
    def basis(s,K,zmin,zmax):
        s.B={}; s.H={}; r=s.r[:,None]
        for l in sorted({o[1] for o in s.occ}):
            z=np.geomspace(zmin,zmax/(1+.6*l),K); N=(2*z)**(l+1.5)/np.sqrt(float(f(2*l+2))); X=N*r**(l+1)*np.exp(-z*r); D=N*((l+1)*r**l-z*r**(l+1))*np.exp(-z*r)
            S=X.T@(s.w[:,None]*X); e,v=np.linalg.eigh(S); ok=e>1e-8; V=v[:,ok]/np.sqrt(e[ok]); s.B[l]=X@V; s.H[l]=s.T(X@V,l,D@V)
    def scf(s,K=18,zmin=.25,zmax=None,it=200,tol=1e-9):
        o=s.occ; s.basis(K,zmin,zmax or 2.2*s.Z+1); C=[None]*len(o); core=0
        for l in s.B:   # 初猜: 遮蔽位
            sc=sum(q for _,_,q in o)-1; V=(s.w*sc*(1-np.exp(-s.r*s.Z**(1/3)*1.0))/s.r)[:,None]*s.B[l]; e,v=np.linalg.eigh(s.H[l]+s.B[l].T@V)
            for a,(n,m,q) in enumerate(o):
                if m==l: C[a]=v[:,n-l-1]
        E0=0; Fo=None
        for i in range(it):
            P=[s.B[o[a][1]]@C[a] for a in range(len(o))]; dens=[p**2 for p in P]; U0=[s.U(d,0) for d in dens]
            vt=sum(q*u for (_,_,q),u in zip(o,U0)); X={}
            for l,Bl in s.B.items():
                X[l]=[]
                for b,(_,m,p) in enumerate(o):
                    M=0
                    for k in range(abs(l-m),l+m+1,2): g=Bl*P[b][:,None]; M=M+.5*tj(l,k,m)*(g.T@(s.w[:,None]*s.U(g,k)))
                    X[l].append(p*M)
            F=[]
            for a,(n,l,q) in enumerate(o):
                Bl=s.B[l]; v=vt-U0[a]; d=dev(l,q)
                for k in range(2,2*l+1,2): v=v+(-(q-1)*(2*l+1)/(4*l+1)*tj(l,k,l)+2*d.get(k,0)/q)*s.U(dens[a],k)
                F.append(s.H[l]+Bl.T@((s.w*v)[:,None]*Bl)-sum(X[l][b] for b in range(len(o)) if b!=a))
            E=s.energy(P,[C[a]@s.H[o[a][1]]@C[a] for a in range(len(o))])
            if i>5 and abs(E-E0)<tol: break
            E0=E; mix=.6 if i<150 else .3
            for l in s.B:
                A=[a for a in range(len(o)) if o[a][1]==l]; n=s.H[l].shape[0]; Co=np.array([C[a] for a in A]).T
                Q,_=np.linalg.qr(np.c_[Co,np.eye(n)]); Q=Q[:,:n]; Q[:,:len(A)]=Co; R=np.zeros((n,n)); W=Q[:,len(A):]
                R[len(A):,len(A):]=W.T@F[A[-1]]@W
                for i1,a in enumerate(A):
                    R[i1,i1]=Co[:,i1]@F[a]@Co[:,i1]; R[len(A):,i1]=W.T@F[a]@Co[:,i1]; R[i1,len(A):]=R[len(A):,i1]
                    for i2,b in enumerate(A[:i1]):
                        qa,qb=o[a][2],o[b][2]; M=(qa*F[a]-qb*F[b])/(qa-qb) if qa!=qb else (F[a]+F[b])/2; R[i1,i2]=R[i2,i1]=Co[:,i1]@M@Co[:,i2]
                occv=np.diag(R)[:len(A)].max(); 
                for j in range(len(A),n): R[j,j]+=.3     # level shift
                e,u=np.linalg.eigh(R); u=Q@u
                Cn=[]
                for i1,a in enumerate(A):
                    j=i1; c=u[:,j]; c=c*np.sign(c@Co[:,i1]); Cn.append(mix*c+(1-mix)*Co[:,i1])
                Cn=np.array(Cn).T; e,u=np.linalg.eigh(Cn.T@Cn); Cn=Cn@(u/np.sqrt(e))@u.T
                for i1,a in enumerate(A): C[a]=Cn[:,i1]
        s.P=P; s.E=E; s.it=i; s.vt=vt; return E
    def zeta(s,a):  # 自旋軌道 (cm-1 以 eV 給)
        q=s.occ[a][2]; v=-s.Z/s.r+s.vt-s.U(s.P[a]**2,0); dv=np.gradient(v,s.dx)/s.r
        return .5*(1/137.036)**2*(s.w@(s.P[a]**2*dv/s.r))*HA
    def one(s):     # 每殼層單一縮放
        o=s.occ; r=s.r
        def orb(x):
            P=[]
            for (n,l,q),z in zip(o,np.exp(x)):
                t=2*z*r/n; p=t**(l+1)*np.exp(-t/2)*eval_genlaguerre(n-l-1,2*l+1,t)
                for (n2,l2,_),p2 in zip(o,P):
                    if l2==l: p=p-p2*(s.w@(p*p2))
                P.append(p/np.sqrt(s.w@p**2))
            return P
        def en(x):
            P=orb(x); return s.energy(P,[s.T(p[:,None],l)[0,0] for p,(_,l,_) in zip(P,o)])
        ne=0; x0=[]
        for (n,l,q) in o:
            inn=sum(qq for (m,_,qq) in o if m<n); sam=sum(qq for (m,_,qq) in o if m==n)-1; x0.append(np.log(max(s.Z-.9*inn-.35*sam,1.)))
        m=minimize(en,x0,method='BFGS',options=dict(gtol=1e-6)); s.E=m.fun; s.P=orb(m.x); s.z=np.exp(m.x); return m.fun
