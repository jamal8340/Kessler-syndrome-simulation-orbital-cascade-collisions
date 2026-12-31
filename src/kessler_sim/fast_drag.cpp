// Forward-only implementation of drag.plan_segments and orbits.secular_rates.
// Input is a copy of due segment rows, in the order specified by drag.WIDTH.
// No ownership transfer or pointers retained across calls.
#include <algorithm>
#include <cmath>
#include <limits>

namespace {
enum Field {START, END, A, E, I, NODE, ARG, M, DA, DE, DNODE, DARG, DM, WIDTH};
struct Model {
    const double *h, *flux, *logrho, *cosE, *weights, *dates, *solar;
    int count;
    double epochYear, cycleStart, cd, densityScale, maxTime, maxAxis, threshold, maxPeri;
    double mu, earth, eq, j2, j4;
    // Opt-in physics, all zero/null for the original entry point.
    double omega=0.;
    int apCount=0;
    const double *apLevels=nullptr, *apLogrho=nullptr, *apSeries=nullptr;

    double series(const double* values, double t) const {
        double year = epochYear + t / 31557600.;
        double last = dates[count-1];
        if (year > last || year < dates[0]) {
            double period = last - cycleStart;
            year -= std::floor((year-cycleStart)/period)*period;
        }
        int k = std::clamp(int(std::upper_bound(dates, dates+count, year)-dates)-1, 0, count-2);
        double w = (year-dates[k])/(dates[k+1]-dates[k]);
        return values[k]+w*(values[k+1]-values[k]);
    }

    double f107(double t) const { return std::clamp(series(solar,t),flux[0],flux[4]); }

    // Log-linear density interpolation in height and F10.7.
    void rates(double a, double e, double am, double inc, double t, double& da, double& de) const {
        double f=f107(t);
        int k=std::min(3,int(std::upper_bound(flux,flux+5,f)-flux)-1);
        double z=(f-flux[k])/(flux[k+1]-flux[k]);
        const double* low=logrho+14*k;
        int q=0;
        double y=0;
        if(apCount) {
            double ap=std::clamp(series(apSeries,t),apLevels[0],apLevels[apCount-1]);
            q=std::clamp(int(std::upper_bound(apLevels,apLevels+apCount,ap)-apLevels)-1,0,apCount-2);
            y=(ap-apLevels[q])/(apLevels[q+1]-apLevels[q]);
        }
        auto node=[&](int j){
            if(!apCount) return low[j]+z*(low[14+j]-low[j]);
            auto at=[&](int level){
                const double* row=apLogrho+14*(level*apCount+q);
                return row[j]+y*(row[14+j]-row[j]);
            };
            double lower=at(k), upper=at(k+1);
            return lower+z*(upper-lower);
        };
        double c=std::cos(inc), h0=std::sqrt(mu*a*(1-e*e));
        da=de=0;
        int j=0;
        double l0=0, slope=0;
        // E increases monotonically on [0,pi], so each height knot is crossed once.
        for(int p=0; p<48; ++p) {
            double w=1-e*cosE[p], r=a*w, alt=std::max(h[0],r-earth);
            if(p==0 || (j<12 && alt>=h[j+1])) {
                while(j<12 && alt>=h[j+1]) ++j;
                l0=node(j);
                double l1=node(j+1);
                slope=(l1-l0)/(h[j+1]-h[j]);
            }
            double rho=std::exp(l0+(alt-h[j])*slope);
            double v=std::sqrt(mu*(2/r-1/a));
            if(omega==0.) {
                double factor=cd*am*densityScale*rho*v*1000.;
                da-=factor*a*(v*v*a/mu)*(w*weights[p]);
                de-=factor*(e+(cosE[p]-e)/w)*(w*weights[p]);
                continue;
            }
            double spin=omega*r, along=v*v-omega*h0*c;
            double vrel=std::sqrt(v*v-2*omega*h0*c+spin*spin*(1-(1-c*c)/2));
            double factor=cd*am*densityScale*rho*vrel*1000.;
            double turn=omega*c*h0*a/(2*mu)*(2*cosE[p]-e*(1+cosE[p]*cosE[p]));
            da-=factor*a*(along*a/mu)*(w*weights[p]);
            de-=factor*(e+(cosE[p]-e)/w-turn)*(w*weights[p]);
        }
        de=e<=1.e-10 ? 0. : std::min(0.,de);
    }

    void precession(double* s, double a, double e) const {
        double c=std::cos(s[I]), c2=c*c, c4=c2*c2, eta=std::sqrt(1-e*e);
        double n=std::sqrt(mu/(a*a*a)), rp=eq/(a*(1-e*e)), q=rp*rp;
        double k=1.5*j2*q*n, k2=.5*k*j2*q, k4=-.46875*j4*q*q*n;
        s[DNODE]=(-k+.5*k2*(4-19*c2)+2*k4*(3-7*c2))*c;
        s[DARG]=-.5*k*(1-5*c2)+.0625*k2*(7-114*c2+395*c4)+k4*(3-36*c2+49*c4);
        s[DM]=n+.5*k*eta*(3*c2-1)+.0625*k2*eta*(13-78*c2+137*c4);
    }

    bool advance(double* s, double am, double until, double& death) const {
        while(s[END]<=until) {
            double dt=s[END]-s[START], t=s[END];
            double a=s[A]+dt*s[DA], e=std::max(0.,s[E]+dt*s[DE]);
            if (a*(1-e)<=threshold+1.e-8) { death=t; break; }
            s[NODE]+=dt*s[DNODE]; s[ARG]+=dt*s[DARG]; s[M]+=dt*s[DM];
            s[START]=t; s[A]=a; s[E]=e;
            if(a*(1-e)>maxPeri) {
                s[DA]=s[DE]=0.;
                s[END]=std::numeric_limits<double>::infinity();
                precession(s,a,e);
                break;
            }
            double da,de;
            auto bound=[&](double limit){
                return std::min({limit,maxAxis/std::max(-da,1.e-300),.002/std::max(-de,1.e-300)});
            };
            rates(a,e,am,s[I],t,da,de);
            dt=bound(maxTime);
            rates(a+da*dt/2,std::max(e+de*dt/2,0.),am,s[I],t+dt/2,da,de);
            dt=bound(dt);
            de=std::max(de,-e/dt);
            auto perigee=[&](double u){return (a+da*u)*(1-e-de*u);};
            if(perigee(dt)<=threshold) {
                double lo=0., hi=dt;
                for(int q=0;q<40;++q) {
                    double mid=(lo+hi)/2;
                    if(perigee(mid)<=threshold) hi=mid; else lo=mid;
                }
                dt=std::max(hi,std::nextafter(t,INFINITY)-t);
            }
            if(!(t+dt>t) || !std::isfinite(da+de+dt)) return false;
            s[DA]=da; s[DE]=de; s[END]=t+dt;
            precession(s,a+da*dt/2,e+de*dt/2);
        }
        return true;
    }
};
}

// ext: [omega, n_ap] and, if n_ap > 0, Ap levels, ln density[5][n_ap][14], Ap on the dates.
extern "C" int advance_ext(int n, double* segments, const double* am, double until,
                           double* deaths, const double* model, int dates, const double* ext) {
    // All model constants, quadrature and atmospheric tables come from Python.
    const double *h=model+13, *f=h+14, *logrho=f+5, *cosE=logrho+70, *weights=cosE+48;
    Model m{h,f,logrho,cosE,weights,weights+48,weights+48+dates,dates,
            model[0],model[1],model[2],model[3],model[4],model[5],model[6],model[7],
            model[8],model[9],model[10],model[11],model[12]};
    if(ext) {
        m.omega=ext[0];
        m.apCount=int(ext[1]);
        if(m.apCount) {
            m.apLevels=ext+2;
            m.apLogrho=m.apLevels+m.apCount;
            m.apSeries=m.apLogrho+70*m.apCount;
        }
    }
    for(int j=0;j<n;++j)
        if(!m.advance(segments+j*WIDTH,am[j],until,deaths[j])) return 1;
    return 0;
}

extern "C" int advance(int n, double* segments, const double* am, double until,
                       double* deaths, const double* model, int dates) {
    return advance_ext(n,segments,am,until,deaths,model,dates,nullptr);
}

// Exact sphere search. A cell of width 4R requires at most one neighbour
// on each axis. Hash collisions add distance checks, never accepted pairs.
#include <vector>
#include <cstdint>
extern "C" int neighbours(int n, const double* r, double radius, int max_pairs, int32_t* pairs) {
    unsigned size=256;
    while(size<4u*n) size*=2;
    std::vector<int> head(size,-1), next(n);
    auto hash=[&](int x,int y,int z){
        return (unsigned(x)*73856093u ^ unsigned(y)*19349663u ^ unsigned(z)*83492791u)&(size-1);
    };
    int count=0;
    for(int i=0;i<n;++i) {
        int base[3],other[3];
        for(int k=0;k<3;++k) {
            double q=r[3*i+k]/(4*radius);
            if(!std::isfinite(q) || std::abs(q)>1.e9) return -2;
            base[k]=int(std::floor(q));
            double f=q-base[k];
            other[k]=(f<0.250001 ? -1 : (f>0.749999 ? 1 : 0));
        }
        unsigned visited[8]; int seen=0;
        for(int x=0;x<=int(other[0]!=0);++x)
        for(int y=0;y<=int(other[1]!=0);++y)
        for(int z=0;z<=int(other[2]!=0);++z) {
            unsigned key=hash(base[0]+x*other[0],base[1]+y*other[1],base[2]+z*other[2]);
            int j=head[key];
            if(j<0 || std::find(visited,visited+seen,key)!=visited+seen) continue;
            visited[seen++]=key;
            for(;j>=0;j=next[j]) {
                double dx=r[3*i]-r[3*j], dy=r[3*i+1]-r[3*j+1], dz=r[3*i+2]-r[3*j+2];
                if(dx*dx+dy*dy+dz*dz<=radius*radius) {
                    if(count>=max_pairs) return -1;
                    pairs[2*count]=j; pairs[2*count+1]=i; ++count;
                }
            }
        }
        unsigned key=hash(base[0],base[1],base[2]);
        next[i]=head[key]; head[key]=i;
    }
    return count;
}
