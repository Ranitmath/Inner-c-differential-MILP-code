"""Minimal exact-integer sparse MILP builder using SciPy/HiGHS."""
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix

class Builder:
    def __init__(self):
        self.names=[]; self.c=[]; self.lb=[]; self.ub=[]; self.integrality=[]
        self.rows=[]; self.columns=[]; self.data=[]; self.lower=[]; self.upper=[]

    def var(self,name,cost=0,lo=0,hi=1):
        j=len(self.c); self.names.append(name); self.c.append(float(cost));
        self.lb.append(float(lo)); self.ub.append(float(hi)); self.integrality.append(1)
        return j

    def _row(self,coeff,lo,hi):
        i=len(self.lower)
        for v,a in coeff.items():
            if a:
                self.rows.append(i); self.columns.append(v); self.data.append(float(a))
        self.lower.append(float(lo)); self.upper.append(float(hi))

    def eq(self,coeff,rhs):self._row(coeff,rhs,rhs)
    def ge(self,coeff,rhs):self._row(coeff,rhs,np.inf)

    def solve(self,time_limit=90):
        mat=coo_matrix((self.data,(self.rows,self.columns)),shape=(len(self.lower),len(self.c))).tocsr()
        result=milp(c=np.array(self.c),integrality=np.array(self.integrality),
            bounds=Bounds(self.lb,self.ub),constraints=LinearConstraint(mat,self.lower,self.upper),
            options={'time_limit':float(time_limit),'mip_rel_gap':1e-9,'disp':False})
        return result,mat.nnz
