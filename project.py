from search import np, keys, basis, delta, weights, profile, minimize
from finish import bounds, choose, export
import sys

def projected(start,scale):
    fixed=keys.index((0,2,4))
    base=start-start[fixed]*delta
    transform=np.delete(np.eye(len(keys)),[0,fixed],axis=0)
    transform[:,0]=-transform@weights
    rad,tan=profile(base,512,32)[1][-2:]
    powers=np.array([rad**first*tan**second for first in range(7) for second in range(7-first)])
    features=((transform@basis).reshape(-1,28,14).transpose(0,2,1)@powers).reshape(len(transform),-1)
    vectors,values,_=np.linalg.svd(features,full_matrices=False)
    transform=(vectors.T@transform)*scale/np.maximum(values[:,None]/6,.002)
    cache={}
    def fun(point):
        key=point.tobytes()
        if key not in cache:
            coeff=base+point@transform
            result=profile(coeff,2048,4096)
            if result is None:return np.full(4,-10.)
            info,data=result
            low,high=bounds(coeff,data)(6e-7)
            cache[key]=np.array([info[0],info[1]-.000112,info[2]-.0002,max(-1.,high-low)])
        return cache[key]
    result=minimize(lambda point:-100*fun(point)[0],np.zeros(len(transform)),method='SLSQP',
        constraints={'type':'ineq','fun':lambda point:fun(point)[1:]},options=dict(maxiter=12,ftol=1e-11,eps=1e-5))
    print(result.message,fun(result.x))
    direction=result.x@transform
    low,high=0.,1.
    for iteration in range(18):
        fraction=(low+high)/2
        trial=base+fraction*direction
        nodes=[profile(trial,mesh,0)[1] for mesh in (4096,8192)]
        floor,ceiling=bounds(trial,np.hstack(nodes))(2.5e-7)
        if floor<ceiling:low=fraction
        else:high=fraction
    print('retained fraction',low)
    return base+low*direction

if __name__=='__main__':
    coeff=projected(np.load(sys.argv[1]),float(sys.argv[2]))
    export(choose(coeff),sys.argv[3])
