import os, sys, itertools, ctypes, json
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.optimize import minimize
sys.dont_write_bytecode=True
sys.path.insert(0,os.getenv('TESTS','../../redteam_audit/hf_openphysics_bench/tasks/elastic-star-compactness/tests')+'/files')
import solver

keys=sorted((key for key in itertools.combinations_with_replacement(range(7),3) if sum(key)<=6),key=sum)
weights=np.array([len(set(itertools.permutations(key))) for key in keys])
basis=np.zeros((len(keys),7,7,14))
for index,key in enumerate(keys):
    for rad,tan,row in solver.Material([(key,1)]).rows:
        basis[index,rad,tan]=np.array(row)*weights[index]
basis=basis[:,np.add.outer(np.arange(7),np.arange(7))<=6].reshape(len(keys),-1).copy()
delta=np.array([{(0,2,4):1,(0,3,3):-2,(1,1,4):-2,(1,2,3):2,(2,2,2):-6}.get(key,0) for key in keys])
run=ctypes.CDLL('./fast.so').run
run.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_void_p]
def profile(coeff,mesh=128,samples=24):
    rows=coeff@basis
    out=np.empty(5+16*(samples+1 if samples else 12*mesh+3))
    count=run(rows.ctypes.data,mesh,samples,out.ctypes.data)
    if count:return out[:5],out[5:5+count*16].reshape(count,16).T

def acoustic(data):
    rho,pr,pt,mod,other,qd,qh,f1,f2,f11,f12,f22,f23,quot,rad,tan=data
    return (1+tan*quot/f1,1+2*rad*f11/f1,1+2*tan*f22/f2,1+rad*quot/f2,
            1+tan*(f22-f23)/f2,rad*tan*(2*f12+quot)**2/(f1*f2),4*tan*(rad-tan)**4/f2)

def constraints(coeff,mesh,samples,eps,limit=980):
    result=profile(coeff,mesh,samples)
    if result is None:return np.full(5+(4*16+10 if samples>=128 else 14*(samples+1)),-10.)
    (compact,mode,disp,radius,bulk),data=result
    rho,pr,pt=data[:3]
    left,right,bot,top,scalar,coupling,slope=acoustic(data)
    def det(first,second,third,fourth):
        prod=first*fourth;other=second*third
        return prod+other+2*np.sqrt(np.maximum(prod*other,1e-24))-coupling
    values=np.concatenate(([compact,mode-.00014,disp-.0002,bulk-.0001,1-abs(coeff)@weights/limit],
          (rho-pt)/rho-eps,pt/rho-eps, left-eps,right-eps,bot-eps,scalar-eps,top-eps,
          1-eps-left,1-eps-right,1-eps-bot,1-eps-scalar,1-eps-top,
          det(left-eps,right-eps,bot-eps,top-eps),det(1-eps-left,1-eps-right,1-eps-bot,1-eps-top)))
    if samples<128:return values
    blocks=values[5:].reshape(14,-1)[[5,8,9,13]]
    minima=blocks[:,1:].reshape(4,16,-1).min(axis=2)
    minima[:,0]=np.minimum(minima[:,0],blocks[:,0])
    remaining=values[5:].reshape(14,-1)[[0,1,2,3,4,6,7,10,11,12]].min(axis=1)
    return np.r_[values[:5],minima.ravel(),remaining]

def seed(pressure=.55,shear=.15):
    coeff=np.zeros(len(keys));coeff[0]=1
    coeff[keys.index((0,1,1))]=shear
    coeff[keys.index((1,1,1))]=(1+pressure)/2-2*shear
    coeff[0]+=1-coeff@weights
    return coeff

def optimize(start,degree,mesh=128,samples=24,eps=1e-5,steps=150,scale=.1,limit=980,reg=None,fd=2e-6,tilt=0,mode=.00014):
    indices=[idx for idx,key in enumerate(keys) if 0<sum(key)<=degree]
    transform=np.eye(len(keys))[indices]*scale
    transform[:,0]=-transform@weights
    if reg:
        rad,tan=profile(start,mesh,32)[1][-2:]
        powers=np.array([rad**first*tan**second for first in range(7) for second in range(7-first)])
        features=((transform@basis).reshape(-1,28,14).transpose(0,2,1)@powers).reshape(len(indices),-1)
        vectors,values,_=np.linalg.svd(features,full_matrices=False)
        transform=(vectors.T@transform)*scale/np.maximum(values[:,None]/6,reg*scale)
    cache={}
    def fun(point):
        key=point.tobytes()
        if key not in cache:
            if len(cache)>200:cache.clear()
            coeff=start+point@transform
            cache[key]=constraints(coeff,mesh,samples,eps,limit)
            cache[key][1]+=.00014-mode
            if tilt:
                cache[key][0]+=tilt*((coeff@basis).reshape(-1,14)[:,1].sum()-.32)
        return cache[key]
    result=minimize(lambda point:-100*fun(point)[0],np.zeros(len(transform)),method='SLSQP',
        constraints={'type':'ineq','fun':lambda point:fun(point)[1:]},options=dict(maxiter=steps,ftol=1e-10,eps=fd))
    coeff=start+result.x@transform
    print(degree,result.message,result.nit,fun(result.x)[0],min(fun(result.x)[1:]),abs(coeff)@weights,flush=True)
    return coeff

if __name__=='__main__':
    if sys.argv[1]=='test':
        for mesh in (4096,8192):
            ref=solver.integrate(solver.Material([((0,0,0),'1/2'),((1,1,1),2)]),mesh)
            diagnostics=profile(seed(.6,0),mesh)[0]
            print(mesh,diagnostics,diagnostics[:4]-[ref[key] for key in ('C','surface_mode','min_mode','radius')])
    else:
        coeff=seed(*map(float,sys.argv[2:]))
        for degree in range(3,7):
            coeff=optimize(coeff,degree)
            np.save(sys.argv[1]+str(degree),coeff)
