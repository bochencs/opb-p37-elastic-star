#include <algorithm>
#include <cmath>
#include <array>
#include <vector>
using namespace std;
using State=array<double,6>;
struct Law {
    double coef[28][14]={};
    double val[14]={},u=0.,v=0.;
    template<int count> void eval(double density,double eta){
        v=pow(eta,2./3);u=(density/v)*(density/v);
        double up[7]={1},vp[7]={1};
        for(int idx=1;idx<=6;idx++){up[idx]=up[idx-1]*u;vp[idx]=vp[idx-1]*v;}
        fill(val,val+count,0.);
        int row=0;
        for(int rad=0;rad<=6;rad++)for(int tan=0;tan<=6-rad;tan++,row++){
            double weight=up[rad]*vp[tan];
            for(int col=0;col<count;col++)val[col]+=weight*coef[row][col];
        }
    }
    State rhs(double radius,State state){
        auto [dens,eta,mass,phi,disp,traction]=state;
        eval<7>(dens,eta);
        const auto &[rho,pr,pt,mod,other,qd,qh,f1,f2,f11,f12,f22,f23,quot]=val;
        (void)f1;(void)f2;(void)f11;(void)f12;(void)f22;(void)f23;(void)quot;
        double metric=1-2*mass/radius,root=sqrt(metric),anis=pt-pr,enthalpy=rho+pr;
        double deta=-3*(eta-dens/root)/radius,dphi=(mass+radius*radius*radius*pr)/(radius*radius*metric);
        double dp=2*anis/radius-enthalpy*dphi,dd=dens/mod*(dp-other*deta/eta);
        double dz=(-(3+3*other/mod)*disp+root*exp(-3*phi)*traction/mod)/radius;
        double diff=(qd-anis)/radius;
        double pot=4*diff*diff+mod*((2*anis-6*qh)/(radius*radius)-4*dp/radius+(6*anis/radius-dp)*dphi-2*enthalpy*pr/metric);
        double dx=3*other*traction/(radius*mod)-exp(3*phi)/root*radius*pot*disp/mod;
        return {dd,deta,radius*radius*rho,dphi,dz,dx};
    }
    State step(double radius,State state,double width){
        auto add=[&](State slope,double scale){for(int idx=0;idx<6;idx++)slope[idx]=state[idx]+scale*slope[idx];return slope;};
        auto first=rhs(radius,state),second=rhs(radius+width/2,add(first,width/2));
        auto third=rhs(radius+width/2,add(second,width/2)),last=rhs(radius+width,add(third,width));
        for(int idx=0;idx<6;idx++)state[idx]+=width*(first[idx]+2*second[idx]+2*third[idx]+last[idx])/6;
        return state;
    }
};
extern "C" int run(double *coeff,int mesh,int samples,double *out){
    Law law;
    for(int r=0;r<28;r++) copy(coeff+14*r,coeff+14*(r+1),law.coef[r]);
    law.eval<7>(1,1);
    const auto &[rho,pr,pt,mod,other,qd,qh,f1,f2,f11,f12,f22,f23,quot]=law.val;
    (void)pt;(void)qd;(void)qh;(void)f1;(void)f2;(void)f11;(void)f12;(void)f22;(void)f23;(void)quot;
    if(pr<=0 || mod<=0)return 0;
    double width=1./mesh,radius=width/4,initial=radius;
    double d2=-((rho+pr)*(rho/3+pr)+rho*other)/(2*mod),h2=(3*d2+rho)/5,chi=3*(mod+other);
    State state={1+d2*radius*radius,1+h2*radius*radius,radius*radius*radius/3,(rho/3+pr)/2*radius*radius,1,chi};
    vector<State> path;path.reserve(3*mesh);
    double minimum=1;
    for(int idx=0;idx<12*mesh;idx++){
        path.push_back(state);
        State next=law.step(radius,state,width);
        if(!(next[0]>0 && next[1]>0 && next[2]<.5*(radius+width) && abs(next[4])<100))return 0;
        law.eval<7>(next[0],next[1]);
        if(law.val[1]<=0){
            double low=0,high=width;
            for(int iter=0;iter<30;iter++){
                double mid=(low+high)/2;
                auto trial=law.step(radius,state,mid);law.eval<7>(trial[0],trial[1]);
                if(law.val[1]>0)low=mid;else high=mid;
            }
            state=law.step(radius,state,(low+high)/2);radius+=(low+high)/2;
            out[0]=state[2]/radius;out[1]=state[5]/(chi*abs(state[4]));out[2]=min(minimum,state[4]);out[3]=radius;out[4]=chi;
            int count=samples?samples+1:idx+3;
            for(int node=0;node<count;node++){
                State current=state;
                if(node==0)current={1,1};
                else if(node<count-1){
                    if(!samples)current=path[node-1];
                    else {
                        double pos=radius*node/samples;
                        int base=max(0,min(idx,int((pos-initial)*mesh)));
                        current=law.step(initial+base*width,path[base],pos-initial-base*width);
                    }
                }
                law.eval<14>(current[0],current[1]);
                double *row=out+5+16*node;
                copy(law.val,law.val+14,row);row[14]=law.u;row[15]=law.v;
            }
            return count;
        }
        state=next;radius+=width;minimum=min(minimum,state[4]);
    }
    return 0;
}
