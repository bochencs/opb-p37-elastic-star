from search import np, optimize
from finish import choose, export
import sys

def polish(start,scale):
    coeff=optimize(start,6,512,1024,1.6e-6,steps=30,scale=scale,reg=.0005,
                   limit=999.98,fd=2e-5,mode=.00012)
    coeff=optimize(coeff,6,2048,4096,4e-7,steps=12,scale=.008,reg=.002,
                   limit=999.98,fd=2e-5,mode=.00012)
    return coeff

if __name__=='__main__':
    coeff=polish(np.load(sys.argv[1]),float(sys.argv[2]))
    np.save(sys.argv[3]+'.npy',coeff)
    export(choose(coeff),sys.argv[3])
