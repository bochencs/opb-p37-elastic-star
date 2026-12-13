import os, sys, json, itertools
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode=True
sys.path.insert(0,os.getenv('TESTS','../../redteam_audit/hf_openphysics_bench/tasks/elastic-star-compactness/tests'))
import check
import solver

directory=Path(sys.argv[1] if len(sys.argv)>1 else 'submission')
material=check.read_submission(directory)
terms=json.loads((directory/'star.json').read_text())['terms']
contributions=[Fraction(term['coefficient'])*len(set(itertools.permutations(term['powers']))) for term in terms]
print('central energy',float(sum(contributions)),'weighted L1',float(sum(map(abs,contributions))/sum(contributions)))
print('central rho,pr,pt,D,E,qd,qh',solver.Problem(material).center)
lower,coarse,fine=check.evaluate(material)
for result in (coarse,fine):
    print({key:value for key,value in result.items() if key!='profile'})
    minima={}
    for radius,state in [(0,[1,1])]+result['profile']:
        values,rad,tan=material.state(*state[:2],True)
        rho,pr,pt,mod,other,qd,qh,f1,f2,f11,f12,f22,f23,quot=values
        left=1+tan*quot/f1
        right=1+2*rad*f11/f1
        bot=1+2*tan*f22/f2
        top=1+rad*quot/f2
        scalar=1+tan*(f22-f23)/f2
        coupling=rad*tan*(2*f12+quot)**2/(f1*f2)
        def determinant(first,second,third,fourth):
            shift=second-first
            delta=fourth-third
            return solver.qmin(shift*delta+coupling,first*delta+shift*third-coupling,first*third)
        candidates=dict(rho=rho,pt=pt,dec=rho-max(pr,pt),mod=mod,inertia=min(f1,f2),
            stretch=min(rad,tan),negative_max_stretch=-max(rad,tan),diagonal=min(left,right,bot,top,scalar),
            complement=1-max(left,right,bot,top,scalar),det=determinant(left,right,bot,top),
            upper_det=determinant(1-left,1-right,1-bot,1-top))
        for name,value in candidates.items():minima[name]=min(value,minima.get(name,value))
    print('unshifted',minima)
print('graded',lower)
