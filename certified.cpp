#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
static_assert(numeric_limits<unsigned>::digits==32);
#ifdef __FAST_MATH__
#error Disable fast math
#endif

// Every finite real operation is enclosed on both sides. The added floor
// also covers any subnormal result.
double dn(double x){
    assert(abs(x)<1e200);
    return x-0x1p-49*(abs(x)+1e-280);
}
double up(double x){
    assert(abs(x)<1e200);
    return x+0x1p-49*(abs(x)+1e-280);
}
struct I {
    double l,h;
    I():l(0),h(0){}
    I(double x):l(x),h(x){}
    I(double a,double b):l(a),h(b){assert(a<=b);}
};
I operator+(I x,I y){return {dn(x.l+y.l),up(x.h+y.h)};}
I operator-(I x,I y){return {dn(x.l-y.h),up(x.h-y.l)};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
    if(x.l>=0&&y.l>=0)return {dn(x.l*y.l),up(x.h*y.h)};
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {dn(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
I operator/(I x,I y){
    assert(y.l>0);
    if(x.l>=0)return {dn(x.l/y.h),up(x.h/y.l)};
    return x*I(dn(1/y.h),up(1/y.l));
}
I hull(I x,I y){return {min(x.l,y.l),max(x.h,y.h)};}
double mag(I x){return max(abs(x.l),abs(x.h));}
I error(double x){assert(x>=0);return {-x,x};}
I square(I x){
    double a=x.l*x.l,b=x.h*x.h;
    return {x.l<=0&&x.h>=0?0:dn(min(a,b)),up(max(a,b))};
}
I rounded(double x){return {dn(x),up(x)};}
const I pi=rounded(3.14159265358979323846);
const I pi2=square(pi);

I exponential(I x) {
    assert(mag(x)<=260);
    x=x/1024;
    I y=1;
    for(int j=15;j>=1;--j)y=1+y*x/j;
    y=y+error(1e-20);
    for(int j=0;j<10;++j)y=square(y);
    return y;
}
I log_pos(double x) {
    assert(x>0);
    int i;
    I a=frexp(x,&i);
    I v=(a-1)/(a+1),v2=square(v),t;
    for(int j=29;j>=1;j-=2)t=I(1)/j+v2*t;
    return 2*v*t+i*rounded(.6931471805599453094)+error(1e-14);
}
struct Hyperbolic {I c,s;};
Hyperbolic series(I x) {
    assert(x.l>=-2.47&&x.h<=7200);
    I c=1,s=1;
    for(int j=360;j>0;j-=2){
        c=1+c*x/(j*(j-1));
        s=1+s*x/(j*(j+1));
    }
    return {c+error(1e-67),s+error(1e-67)};
}
struct Row {I k[2],m[2];};
Row combine(Row a,Row b){
    for(int j=0;j<2;j++){
        a.k[j]=hull(a.k[j],b.k[j]);
        a.m[j]=hull(a.m[j],b.m[j]);
    }
    return a;
}
constexpr int rate=128,start=-7*rate,n=12*rate;
constexpr double hd=1./128,wd=.5/rate;
struct Sample {I S,G,x,w;};
struct Sum {
    I k,m,a,b,c,d,u,v;
    void subtract(Sum t){
        k=k-t.k;m=m-t.m;a=a-t.a;b=b-t.b;c=c-t.c;d=d-t.d;u=u+t.u;v=v+t.v;
    }
};
vector<Sample> samples(I h) {
    constexpr double nodes[]={
        .18343464249564980494,.52553240991632898582,
        .79666647741362673959,.96028985649753623168};
    constexpr double weights[]={
        .36268378337836198297,.31370664587788728734,
        .22238103445337447054,.10122853629037625915};
    vector<Sample> result;
    for(double a=0x1p-28;a<16;){
        double b=min(16.,a+min(.03125,a/16));
        I width=I(b)-a;
        assert(b>a&&width.h<.5005*min(a/8,1./16));
        for(int j=0;j<4;++j)for(double sign:{-1.,1.}){
            I z=(I(a)+b+width*sign*rounded(nodes[j]))*.5;
            I x=square(z),q=pi2*h*x;
            auto [c,s]=series(q);
            result.push_back({q*square(s),c/s,x,rounded(weights[j])*width*z*exponential(-x)});
        }
        a=b;
    }
    return result;
}
struct Kernels {
    Row table[11][n];
    double small_k,small_m,large_k,large_m;
    Row pick(double l,double r) const {
        int a=clamp(int((I(l)*rate-start).l),0,n-1);
        int b=clamp(int((I(r)*rate-start).h),0,n-1);
        assert(b>=a);
        int k=31-__builtin_clz(1+b-a);
        return combine(table[k][a],table[k][b+1-(1<<k)]);
    }
    void prepare(int index) {
        I h=exponential((index+.5)/64);
        Sum vals[2][n];
        for(int j=0;j<2;j++){
            auto sf=samples(h);
            for(int i=0;i<n;i++){
                I w=h*exponential((i+.5+start)/rate);
                auto [cosh_r,sinhc_r]=series(pi2*(w-.25));
                I C=square(cosh_r),L=pi2*w*sinhc_r/cosh_r;
                assert(C.l>0&&L.l>0);
                Sum s;
                for(auto [S,G,x,weight]:sf){
                    I den=S+C;
                    I d=(S/den)*weight,q=d*(C/den);
                    I U=G-L,l=I(mag(U))*hd+L*wd;
                    I e=.511*(G*(hd*hd)+L*((hd+wd)*(hd+wd)));
                    I y=l+e;
                    assert(y.h<1.1);
                    I rem=q*(e+.5*square(y)/square(1-y*.5));
                    I dq=U*q,bq=L*q;
                    s.k=s.k+d;s.m=s.m+x*d;s.a=s.a+dq;s.b=s.b-bq;
                    s.c=s.c+x*dq;s.d=s.d-x*bq;s.u=s.u+rem;s.v=s.v+x*rem;
                }
                // Uniform Gauss and tail errors for any point in the parameter box.
                s.u=s.u+1e-9*s.k+1e-107;
                s.v=s.v+1e-9*s.m+1e-107;
                vals[j][i]=s;
            }
            h=h*2014102/1007825;
        }
        for(int i=0;i<n;i++){
            vals[0][i].subtract(vals[1][i]);
            for(int j=0;j<2;j++){
                auto [k,m,a,b,c,d,u,v]=vals[1-j][i];
                I e=I(mag(a))*hd+I(mag(b))*wd+u;
                I K=k+error(e.h);
                assert(K.l>0);
                I mean=m/k;
                I f=(I(mag(c-mean*a))*hd+I(mag(d-mean*b))*wd+v+mag(mean)*u)/K;
                table[0][i].k[j]=K;
                table[0][i].m[j]=mean+error(f.h);
            }
        }
        Row left=table[0][0],right=table[0][n-1];
        assert(left.m[1].l>=0&&right.m[1].l>=0);
        small_k=(1-left.k[0]).h;
        small_m=(1-left.k[0]*left.m[0]).h;
        large_k=(right.k[0]+right.k[1]).h;
        large_m=(right.k[0]*right.m[0]+right.k[1]*right.m[1]).h;
        assert(small_k>0&&small_m>0&&large_k>0&&large_m>0);
        for(int i=1;i<11;i++)for(int a=0;a+(1<<i)<=n;a++)
            table[i][a]=combine(table[i-1][a],table[i-1][a+(1<<(i-1))]);
    }
};
struct Item {I mass;double energy;};
struct Measure {
    double s=0,b=0,discard_k=1e-48,discard_m=1e-48;
    int n=0;
    Item data[4600];
    void add(I weight,double energy){
        assert(weight.h>=0&&n<4600);
        weight.l=max(0.,weight.l);
        s+=(weight.l+weight.h)*energy;
        b+=weight.l+weight.h;
        data[n++]={weight,energy};
    }
    void discard(I k,I m){
        discard_k=up(discard_k+k.h);
        discard_m=up(discard_m+m.h);
    }
    // Propose a threshold. Only test() certifies the two strict inequalities.
    double guess(bool high) const {
        if(b<=0)return high?1e8:-1e8;
        double x=s/b;
        for(int it=0;it<3;it++){
            double c=0,d=0;
            for(int k=0;k<n;k++){
                auto [weight,e]=data[k];
                double w=(high?e>x:e<x)?weight.h:weight.l;
                c+=w*e;d+=w;
            }
            if(d<=0)return high?1e8:-1e8;
            double nx=c/d;
            if(abs(nx-x)<1e-7)return nx;
            x=nx;
        }
        return x;
    }
    bool test(double threshold,int sign,I &massBound,double &residual) const {
        assert(isfinite(threshold));
        double sum=0;
        I mass;
        for(int k=0;k<n;k++){
            auto [w,e]=data[k];
            double lower=dn(sign*(e-threshold));
            sum=dn(sum+dn(lower*(lower<0?w.h:w.l)));
            mass=mass+w;
        }
        I loss=I(discard_m)+abs(threshold)*I(discard_k);
        massBound=mass+error(discard_k);
        residual=dn(sum-loss.h);
        return massBound.l>0&&residual>0;
    }
};
struct Box {double q,Q,p,P,b,B;};
I mills(I a,int order){
    I y;
    for(int i=order;i>0;i--)y=i/(a+y);
    return 1/(a+y);
}
struct Slice {I width,energy;};
struct Partition {
    Slice narrow[4096],wide[2176];
    int res;
    void generate(int r){
        res=r;
        for(int i=0;i<17*r;++i){
            double l=double(i)/r-12,h=l+1./r;
            I y=exponential(l),z=exponential(h);
            wide[i]={z-y,square(hull(y,z)-1)*.5};
        }
        for(int i=0;i<32*r;++i){
            double l=double(i)/r-16,h=l+1./r;
            I e=square(I(l,h))*.5;
            I main=exponential(-.5*square(I(l+h)*.5))/r;
            I rem=exponential(-e.l)*(1+2*e)/(24*r*r*r);
            narrow[i]={main+error(rem.h),e};
        }
    }
};
Partition mesh[5];
struct Check {
    Kernels ker;
    long long attempted=0,passed=0,cost=0,failed=0;
    bool certify(Box box,bool wide,int level){
        auto [q,Q,p,P,b,B]=box;
        Measure m[2];
        I a2;
        if(wide){
            I a=I(1)/q,A=I(1)/Q;
            I lo=q*exponential(-.5*square(a))*mills(a,255);
            I top=mills(A,256);
            I hi=Q*exponential(-.5*square(A))*top;
            m[0].add(hull(lo,hi),(1.5+.5*A/top).l);
            I loss=6.2e-6*exponential(-.49998*square(A));
            for(auto &z:m)z.discard(loss,loss*(1+.5*square(a)));
            a2=square(I(1)/I(q,Q));
        }
        int res=mesh[level].res;
        int count=(wide?17:32)*res;
        for(int i=0;i<count;++i){
            double l=double(i)/res-(wide?12:16),r=l+1./res;
            I weight,e,t;
            if(wide){
                auto row=mesh[level].wide[i];
                e=row.energy*a2;
                if(e.l>125)continue;
                double lo=e.h>129?0:exponential(-e.h).l;
                weight=row.width*I(lo,exponential(-e.l).h);
                t=I(b,B)+I(p,P)*I(l,r);
            }else{
                auto row=mesh[level].narrow[i];
                e=row.energy;weight=row.width;
                I y=1+I(l,r)*I(q,Q);
                t=I(b,B)+I(p,P)*hull(log_pos(max(y.l,0x1p-32)),log_pos(max(y.h,0x1p-32)));
            }
            if(t.l< -7){
                for(auto &z:m)z.discard(weight*ker.small_k,weight*(ker.small_m+e*ker.small_k));
                if(t.h< -7){
                    m[0].add(weight,(1+e).l);
                    continue;
                }
            }
            if(t.h>=5){
                for(auto &z:m)z.discard(weight*ker.large_k,weight*(ker.large_m+e*ker.large_k));
                if(t.l>=5)continue;
            }
            Row x=ker.pick(t.l,t.h);
            if(t.l< -7)x=combine(x,Row{{I(1),I(0)},{I(1),x.m[1]}});
            if(t.h>=5)for(auto &k:x.k)k.l=0;
            m[0].add(x.k[0]*weight,(x.m[0]+e).l);
            m[1].add(x.k[1]*weight,(x.m[1]+e).h);
        }
        cost+=m[0].n;
        double lo=m[0].guess(false),hi=m[1].guess(true);
        if(lo<=hi)return false;
        double threshold=(lo+hi)/2;
        I D,A;
        double d,a;
        if(!m[0].test(threshold,1,D,d)||!m[1].test(threshold,-1,A,a))return false;
        I lower=(A*(I(d)/D)+a)/(D+A);
        return lower.l>1.01e-5;
    }
    void solve(Box box,bool wide){
        auto [q,Q,p,P,b,B]=box;
        if(failed>=10)return;
        ++attempted;
        double a=wide?(Q-q)/q:8*(Q-q);
        double c=.4*(P-p),d=B-b;
        double w=max({a,c,d});
        if(w<.45){
            int level=w>.15?0:(w>.065?1:(w>.022?2:3));
            if(certify(box,wide,level)){passed++;return;}
            if(w<.007){
                if(certify(box,wide,4)){passed++;return;}
                if(failed++==0)fprintf(stderr,"Failed q=%g p=%g b=%g\n",q,p,b);
                return;
            }
        }
        Box x=box,y=box;
        if(w==a)x.Q=y.q=.5*(q+Q);
        else if(w==c)x.P=y.p=(p+P)*.5;
        else x.B=y.b=(b+B)*.5;
        solve(x,wide);
        solve(y,wide);
    }
    bool run(int index){
        ker.prepare(index);
        solve({0,.1875,1,3,-.375,4.40625},false);
        solve({.1875,.25,1,3,-.375,4.40625},true);
        for(double q=.25;q<4;q*=2)solve({q,q*2,1,3,-.375,4.40625},true);
        printf("slab %d visited %lld leaves %lld failed %lld bins %lld\n",index,attempted,passed,failed,cost);
        fflush(stdout);
        return failed==0;
    }
};
int main(int argc,char**argv){
    assert(fegetround()==FE_TONEAREST);
    int start=argc>1?atoi(argv[1]):-146;
    int end=argc>2?atoi(argv[2]):18;
    assert(start>=-146&&start<end&&end<=18);
    for(int j=0;j<5;j++)mesh[j].generate(8<<j);
    int failed=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,1) reduction(+:failed)
#endif
    for(int i=start;i<end;i++){
        Check check;
        if(!check.run(i))failed++;
    }
    printf("slabs [%d,%d) failed %d\n",start,end,failed);
    return failed>0;
}
