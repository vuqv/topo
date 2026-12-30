import numpy as np
kT=0.0019872*298.15;E0=0.000132
g=lambda x,e:e*(13*x**12-18*x**10+4*x**6)
w=lambda x,e:np.where(x>1,e*(x**6-1)**2,0.)
def bis(F,a,b):
    fa=F(a)
    for _ in range(200):
        m=(a+b)/2
        if (F(m)>0)==(fa>0):a=m
        else:b=m
    return m
core=lambda f,e,U:1/bis(lambda x:float(f(x,e))-U,1.25 if f is g else 1.000001,8)
r=np.linspace(.05,3,200000)
def B(f,e,c=1):
    y=(1-np.exp(-np.clip(f(c/r,e)/kT,-50,500)))*r*r
    return 2*np.pi*((y[1:]+y[:-1])/2*np.diff(r)).sum()+2*np.pi*.05**3/3
e=bis(lambda e:B(w,e)-B(g,E0),1e-5,.05)
c=bis(lambda c:B(w,.2,c)-B(g,E0),.4,1)
print("matched eps kcal",e,"kJ",e*4.184,"R scale",c,"B2 ratio",B(w,.2)/B(g,E0))
for U in(.1,1,3,10):print(U,*[round(v,4) for v in(core(g,E0,U*kT),core(w,.2,U*kT),core(w,e,U*kT),c*core(w,.2,U*kT))])
for a,b in((.2,.2),(.2,e),(e,e)):
    m=(a*b)**.5;print("geom",round(m,5),"core",round(core(w,m,kT),4),"B2 rel",B(w,m)/B(g,E0))
for n,R in(("TIS P-P",3.78),("riboP-riboP",12.895),("riboP-Lys",6.448+3.572),("TISP-riboP",1.89+6.448)):print(n,R,"core 12-10-6",round(R*core(g,E0,kT),2),"AH.2",round(R*core(w,.2,kT),2))
