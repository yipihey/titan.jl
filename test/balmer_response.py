"""Steady hydrogen response in a single shell. Gas and non-Balmer fields are fixed."""
from dataclasses import replace
from decimal import Decimal, localcontext
from math import fsum, isfinite

from balmer_shell import solve
from check_optical_lines import EV_ERG, L_SUN
from cloud_spectrum import check


def linear(matrix,b):
    """Small dense system with partial pivoting. The caller supplies scaled rows."""
    a=[row+[rhs] for row,rhs in zip(matrix,b,strict=True)]
    n=len(a)
    for i in range(n):
        j=max(range(i,n),key=lambda k:abs(a[k][i]))
        a[i],a[j]=a[j],a[i]
        row=a[i]
        check(row[i]!=0,"Singular balance")
        for j in range(i+1,n):
            f=a[j][i]/row[i]
            for k in range(i+1,n+1):
                a[j][k]-=f*row[k]
    x=[0.]*n
    for i in reversed(range(n)):
        x[i]=(a[i][n]-sum(a[i][j]*x[j] for j in range(i+1,n)))/a[i][i]
    return x


class Atom:
    """Indices are zero based here. The last row of P describes the ion reservoir."""
    def __init__(self,material,levels,rates,components,layers,volume):
        self.n=len(levels)
        check([r["i"] for r in levels]==list(range(1,self.n+1)), "Invalid level order")
        self.volume=volume
        self.p=[[Decimal(0)]*(self.n+1) for _ in range(self.n+1)]
        for r in rates:
            i,j=int(r["i"])-1,int(r["j"])-1
            check(0<=i<=self.n and 0<=j<=self.n and self.p[i][j]==0 and i!=j and r["p"]>0,
                  "Duplicate or invalid rate")
            self.p[i][j]=Decimal(r["p"])
        self.material=material
        self.levels=levels
        self.base=[r["density"] for r in levels]
        self.layers=layers
        self.parts=[[] for _ in layers]
        for r in components:
            i,j=int(r["u"])-1,int(r["l"])-1
            k=int(r["upper_n"])-3
            check(0<=k<len(layers) and 0<j<i<self.n and r["nu"]==self.base[i] and
                  r["nl"]==self.base[j],"Invalid transition or changed population")
            # A times the original photon occupation. Only the stimulated
            # and absorption rates depend on the local radiation response.
            rate=r["pref"]/(r["ev"]*EV_ERG)*r["occupation"]
            ratio=r["g_ratio"]*r["w"]
            self.parts[k].append((i,j,rate,ratio,r["pref"]*volume/L_SUN,r["occupation"]))
        check(len(layers)==14 and all(self.parts),"Missing Balmer member")

    def matrix(self,y):
        p=[row.copy() for row in self.p]
        for shift,parts in zip(y,self.parts,strict=True):
            check(isfinite(shift) and shift>=-1,"Negative radiation")
            for i,j,rate,ratio,_,_ in parts:
                p[i][j]+=Decimal(rate*shift)
                p[j][i]+=Decimal(rate*ratio*shift)
        return p

    def balance(self,p):
        # Ground population is set by the total number of neutral atoms.
        # Include the unresolved Rydberg tail tied to the highest shell.
        a=[[1+Decimal(r["tail"]) for r in self.levels]]
        scale=[Decimal(1)]
        for i in range(1,self.n):
            scale.append(sum(p[i]))
            a.append([Decimal(1) if j==i else -p[j][i]/scale[i] for j in range(self.n)])
        return a,scale

    def populations(self,y):
        # Fast sublevel collisions nearly cancel. Solve independently
        # with more than twice binary64 precision to check that cancellation.
        with localcontext() as ctx:
            ctx.prec=36
            p=self.matrix(y)
            a,scale=self.balance(p)
            b=[Decimal(self.material["nH"])]
            for i in range(1,self.n):
                b.append(p[-1][i]*Decimal(self.material["nHp"])/scale[i])
            x=list(map(float,linear(a,b)))
        check(all(isfinite(v) and v>0 for v in x),"Nonpositive level population")
        return x

    def update(self,x):
        # The only changed inputs to the ray problem are emissivity
        # and stimulated-corrected depth. Work in differences from the
        # measured state to preserve small signed source terms.
        dx=[v-u for v,u in zip(x,self.base,strict=True)]
        for layer,parts in zip(self.layers,self.parts,strict=True):
            emit=fsum(f*dx[i] for i,j,_,r,f,o in parts)
            change=fsum(f*o*(r*dx[j]-dx[i]) for i,j,_,r,f,o in parts)
            initial=fsum(f*o*(r*self.base[j]-self.base[i]) for i,j,_,r,f,o in parts)
            factor=1+change/initial
            check(factor>0,"Inverted line")
            yield replace(layer,line=fsum((layer.line,emit,-change)),
                          continuum=layer.continuum*factor,line_depth=layer.line_depth*factor),initial+change


def evaluate(atom,y,grid):
    x=atom.populations(y)
    layers=list(atom.update(x))
    rays=[solve(q,**grid) for q,_ in layers]
    residual=[(q.line-r["net"])/absorption-shift
              for (q,absorption),r,shift in zip(layers,rays,y,strict=True)]
    return x,layers,rays,residual


def jacobian(atom,y,x,layers,rays,grid):
    """Differentiate the 14 line occupations through the 26-level solve."""
    # Differentiate the level matrix at fixed photon occupation. Each
    # forcing moves atoms between an upper and a lower excited state.
    with localcontext() as ctx:
        ctx.prec=36
        a,scale=atom.balance(atom.matrix(y))
        directions=[]
        for parts in atom.parts:
            rhs=[Decimal(0)]*atom.n
            for i,j,rate,r,_,_ in parts:
                delta=Decimal(rate*(r*x[j]-x[i]))
                rhs[i]+=delta
                rhs[j]-=delta
            directions.append(list(map(float,linear(a,[v/s for v,s in zip(rhs,scale)]))))
    jac=[]
    for k,((q,d),power,parts) in enumerate(zip(layers,rays,atom.parts,strict=True)):
        # At fixed depth transport is linear in both source contrasts.
        beta=solve(replace(q,line=1.,continuum=0.),**grid)["net"]
        # A fractional absorption change scales both depth and the
        # continuum contrast. Only this derivative needs differencing.
        def net(t):
            return solve(replace(q,line_depth=q.line_depth*t,continuum=q.continuum*t),**grid)["net"]
        h=2.**-17  # centred difference, near cube root of binary64 epsilon
        derivative=(net(1+h)-net(1-h))/(2*h)
        mean=(q.line-power["net"])/d
        row=[]
        for j,dx in enumerate(directions):
            de=fsum(f*dx[u] for u,l,_,r,f,o in parts)
            dd=fsum(f*o*(r*dx[l]-dx[u]) for u,l,_,r,f,o in parts)
            row.append(((1-beta)*(de-dd)-(mean+derivative/d)*dd)/d-(j==k))
        jac.append(row)
    return jac


def iterate(atom,grid,tol,*,y=None,jac=None,limit=12):
    """Recompute transfer at each iterate. An optional supplied Jacobian stays fixed."""
    n=len(atom.layers)
    if y is None:
        y=[0.]*n
    reuse=jac is not None
    for count in range(1,limit+1):
        x,layers,rays,f=evaluate(atom,y,grid)
        if max(map(abs,f))<=tol:
            return dict(x=x,layers=layers,rays=rays,f=f,y=y,jac=jac,count=count)
        if not reuse:
            jac=jacobian(atom,y,x,layers,rays,grid)
        dy=linear(jac,[-v for v in f])
        y=[u+v for u,v in zip(y,dy)]
    raise ValueError(f"Unconverged radiation response after {limit} evaluations")
