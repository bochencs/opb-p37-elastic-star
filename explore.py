import sys
from search import seed, optimize, np, profile

def explore(index,prefix):
    pressure,shear=[(.55,.15),(.28,.14),(.4,.17),(.34,.12),(.3,.18),(.45,.1),(.6,.06)][index]
    coeff=seed(pressure,shear)
    for degree in (3,4,5,6):
        coeff=optimize(coeff,degree,steps=150,scale=.1)
        np.save(prefix+str(degree),coeff)
    for stage,reg in enumerate([.003,.0005,.0001]):
        coeff=optimize(coeff,6,128,32,steps=160,scale=.12,reg=reg,limit=999.9)
        np.save(prefix+'s'+str(stage),coeff)
    for stage,(mesh,samples,eps,steps) in enumerate([(128,128,1e-5,120),(256,256,3e-6,90),(512,1024,2e-6,30),(2048,4096,7e-7,10)]):
        coeff=optimize(coeff,6,mesh,samples,eps,steps=steps,scale=.06 if stage<2 else .01,reg=.0003 if stage<2 else .002,limit=999.97,fd=1e-5)
        np.save(prefix+'p'+str(stage),coeff)
    print(profile(coeff,4096,0)[0])

if __name__=='__main__':
    explore(int(sys.argv[1]),sys.argv[2])
