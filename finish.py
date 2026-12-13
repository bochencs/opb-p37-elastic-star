from search import keys, weights, delta, profile, acoustic
import numpy as np
import sys, json, pathlib

def budget(coeff):
    active=delta!=0
    breaks=-coeff[active]/delta[active]
    width=10000/abs(delta[active])
    lower=max(breaks-width)
    upper=min(breaks+width)
    if max(abs(coeff[~active]))>10000:return 1,-1
    for signs in range(32):
        direction=np.where((signs>>np.arange(5))&1,1,-1)*weights[active]
        room=999.999999-abs(coeff[~active])@weights[~active]-direction@coeff[active]
        slope=direction@delta[active]
        if slope>0:upper=min(upper,room/slope)
        elif slope<0:lower=max(lower,room/slope)
        elif room<0:return 1,-1
    return lower,upper

def bounds(base,data):
    lower,upper=budget(base)
    left,right,bot,top,scalar,coupling,slope=acoustic(data)
    def interval(eps):
        def bound(first,second,third,fourth,fifth):
            if min(first.min(),second.min(),fourth.min())<=eps:return np.inf
            need=np.maximum(0,np.sqrt(coupling)-np.sqrt((first-eps)*(fourth-eps)))**2/(second-eps)
            gap=np.maximum(need+eps-third,eps-fifth)
            if np.any((slope==0)&(gap>0)):return np.inf
            return np.max(np.divide(gap,slope,out=np.full_like(gap,-np.inf),where=slope>0))
        return max(lower,bound(left,right,bot,top,scalar)),min(upper,-bound(1-left,1-right,1-bot,1-top,1-scalar))
    return interval

def choose(coeff):
    base=coeff-coeff[keys.index((0,2,4))]*delta
    nodes=[]
    for mesh in (4096,8192):
        info,data=profile(base,mesh,0)
        print(mesh,info)
        nodes.append(data)
    interval=bounds(base,np.hstack(nodes))
    print('unshifted',interval(0))
    low,high=0.,.5
    for iteration in range(45):
        mid=(low+high)/2
        floor,ceiling=interval(mid)
        if floor<ceiling:low=mid
        else:high=mid
    floor,ceiling=interval(.95*low)
    print('speed slack',low,'interior interval',floor,ceiling)
    if not floor<ceiling:raise ValueError('no admissible amplitude')
    return base+delta*((floor+ceiling)/2)

def export(coeff,directory):
    directory=pathlib.Path(directory)
    directory.mkdir(exist_ok=True)
    terms=[dict(powers=key,coefficient=f'{value:.17f}') for key,value in zip(keys,coeff) if value]
    (directory/'star.json').write_text(json.dumps(dict(terms=terms),indent=2)+'\n')

if __name__=='__main__':
    export(choose(np.load(sys.argv[1])),sys.argv[2])
