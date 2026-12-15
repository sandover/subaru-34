// Exhaustive constant-acceleration screen, in time order. Units AU, day, radian.
#include <cmath>
#include <vector>
struct V {
    double x,y,z;
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
    V operator*(double f)const{return {x*f,y*f,z*f};}
    double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
    double sq()const{return dot(*this);}
};
constexpr double mu=.0002959122082855911, arc=206264.806247;
struct Row {
    double t;
    V obs,vo,s,e,n;
    double east,north,tol;
    double range(double r)const{
        double l=obs.dot(s);
        return sqrt(r*r-obs.sq()+l*l)-l;
    }
    bool matches(V v,double d)const{
        V u=(v-vo)*(arc/24/d);
        double x=u.dot(e)-east,y=u.dot(n)-north;
        return x*x+y*y<=tol*tol;
    }
};
extern "C" int screen(int N,int M,const Row* a,const double* radii,
                      const unsigned char* allowed,double* out,int cap,long long* count){
    int used=0;
    double lim=pow(2*sin(4.5*M_PI/360),2);
    for(int i=0;i<N;i++){
        auto &b=a[i];
        for(int j=i+1;j<N;j++){
            auto &c=a[j];
            double dt=c.t-b.t;
            if(dt>45)break;
            if(dt<2 || (b.s-c.s).sq()>lim)continue;
            count[0]++;
            bool hit=false;
            for(int m=0;m<M;m++){
                if(!allowed[i*M+m] || !allowed[j*M+m])continue;
                count[1]+=3;
                double r=radii[m],d=b.range(r),esc=sqrt(2*mu/r);
                V p=b.obs+b.s*d, acc=p*(-mu/(r*r*r));
                for(double f:{-.75,0.,.75}){
                    double d1=c.range(r+f*esc*dt);
                    V v=(c.obs+c.s*d1-p)*(1/dt)-acc*(dt*.5);
                    if(v.sq()>1.21*esc*esc || !b.matches(v,d) || !c.matches(v+acc*dt,d1))continue;
                    if(!hit)count[2]++;
                    hit=true;
                    count[3]++;
                    for(int k=i+1;k<j;k++){
                        auto &h=a[k];
                        double t=h.t-b.t;
                        if(t<.85 || c.t-h.t<.85 || (b.s-h.s).sq()>lim)continue;
                        count[4]++;
                        V u=p+v*t+acc*(.5*t*t)-h.obs;
                        double dist=sqrt(u.sq()),err=sqrt((u*(1/dist)-h.s).sq())*arc;
                        if(err>=42 || !h.matches(v+acc*t,dist))continue;
                        if(used>=cap)return -1;
                        double* o=out+5*used++;
                        o[0]=i;o[1]=k;o[2]=j;o[3]=err;o[4]=r;
                    }
                }
            }
        }
    }
    return used;
}
