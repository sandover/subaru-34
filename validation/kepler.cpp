// Optional scalar implementation of fp_screen.kepler_propagate for small arrays.
#include <cmath>
static void stumpff(double z, double &s, double &c) {
    if (z>1e-6) {
        double w=sqrt(z);
        s=(w-sin(w))/(w*w*w);
        c=(1-cos(w))/z;
    } else if (z< -1e-6) {
        double w=sqrt(-z);
        c=(cosh(w)-1)/(w*w);
        // For negative z, S uses sinh and C uses cosh.
        s=(sinh(w)-w)/(w*w*w);
    } else {
        s=1./6-z/120+z*z/5040;
        c=.5-z/24+z*z/720;
    }
}
extern "C" void propagate(const double *x,const double *dt,int n,double *out) {
    constexpr double mu=.0002959122082855911;
    double rr=0,rv=0,vv=0;
    for(int k=0;k<3;k++){
        rr+=x[k]*x[k];
        rv+=x[k]*x[k+3];
        vv+=x[k+3]*x[k+3];
    }
    double r=sqrt(rr),sig=rv/sqrt(mu),alpha=2/r-vv/mu;
    for(int i=0;i<n;i++){
        double t=dt[i], chi=sqrt(mu)*t*(alpha>1e-9?alpha:1/r),s,c;
        for(int j=0;j<50;j++){
            double z=alpha*chi*chi;
            stumpff(z,s,c);
            double f=sig*chi*chi*c+(1-alpha*r)*chi*chi*chi*s+r*chi-sqrt(mu)*t;
            double deriv=sig*chi*(1-z*s)+(1-alpha*r)*chi*chi*c+r;
            double step=f/deriv;
            chi-=step;
            if(fabs(step)<1e-13)break;
        }
        stumpff(alpha*chi*chi,s,c);
        for(int k=0;k<3;k++)
            out[i*3+k]=(1-chi*chi*c/r)*x[k]+(t-chi*chi*chi*s/sqrt(mu))*x[k+3];
    }
}
