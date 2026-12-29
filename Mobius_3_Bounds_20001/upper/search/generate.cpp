// Candidate search only. The verifier uses integer arithmetic.
#include <cmath>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace std;
using R=long double;
using List=vector<R>;
const R pi=acosl(-1.L);
R u,bstar;
List tail;
R cot(R x){ return 1.L/tanl(x); }
struct Point { R x,y; };
Point ray(R angle) {return {cosl(angle),sinl(angle)};}
Point operator+(Point a,Point b){return {a.x+b.x,a.y+b.y};}
Point operator-(Point a,Point b){return {a.x-b.x,a.y-b.y};}
Point operator*(R t,Point a){return {t*a.x,t*a.y};}
Point J(Point a){return {-a.y,a.x};}
R dot(Point a,Point b){return a.x*b.x+a.y*b.y;}
R cross(Point a,Point b){return a.x*b.y-a.y*b.x;}
struct Fan {
    int n,k;
    R delta,e,y,qC,br;
    List q,a,b;
    Fan(int n,int k):n(n),k(k),delta(.003L/k),q(n+k+2),a(n+k+1),b(n+k+1){}
    // Start at the last crease and work backwards along the short chain.
    void end_geometry(R beta){
        R a0=-pi+2*atanl(u);
        R h=cot(.5L*(a0-bstar));
        Point P=J(ray(a0))-h*ray(a0)-delta*ray(-beta);
        int l=tail.size();
        for(int j=l-2;j>=0;j-=2){
            R h1=cot(.5L*(tail[j+1]-tail[j]));
            R h0=(j==0?0:cot(.5L*(tail[j]-tail[j-1])));
            P=P-(h1+h0)*ray(tail[j]);
        }
        R H=P.y/sinl(tail[0]);
        qC=P.x-H*cosl(tail[0]);
        br=tail[0]-2*atan2l(1,H)+2*pi;
        R hr=cot(.5L*(br+beta));
        e=qC+(delta-hr)*cosl(beta)-sinl(beta);
        y=(delta-hr)*sinl(beta)+cosl(beta);
    }
    R contact(R z,R angle){
        R H=(z+sinl(angle)-u*cosl(angle))/(cosl(angle)+u*sinl(angle));
        return angle+2*atan2l(1,H);
    }
    R backward(R z,R p,R beta){
        R x=p-e, t=x*cosl(beta)+y*sinl(beta), D=(p-z)*(z+p-2*e);
        R s=D/(t+sqrtl(t*t-D));
        return atan2l(y,z-e)+atan2l(y-s*sinl(beta),x-s*cosl(beta))-beta;
    }
    void left(){
        R end=hypotl(1,u), start=(e-u*y)/(1-y);
        for(int i=1;i<=n+1;i++){
            R x=R(i-1)/n;
            q[i]=start+(end-start)*x*(.78L+.22L*x);
        }
        q[n+1]=end;
        R beta=bstar;
        for(int i=n;i>1;i--){
            a[i]=backward(q[i],q[i+1],beta);
            b[i]=beta;
            beta=contact(q[i],a[i]);
        }
        auto mismatch=[&](R z){
            return contact(z,backward(z,q[2],beta))-2*atan2l(y,z-e);
        };
        R lo=start-.001L,hi=start+.001L;
        R s=mismatch(lo);
        for(int j=0;j<60;j++){
            R mid=(lo+hi)/2;
            if(s*mismatch(mid)>0)lo=mid;else hi=mid;
        }
        q[1]=(lo+hi)/2;
        b[1]=beta;
        a[1]=backward(q[1],q[2],beta);
        b[0]=2*atan2l(y,q[1]-e);
    }
    void forward(int i){
        R z=q[i], p=q[i+1], b0=b[i-1], x=z-e;
        R th=atan2l(y,p-e),D=(p-z)*(p+z-2*e);
        R aa=2*atan2l(y,x)-b0;
        R bb=0;
        for(int j=0;j<6;j++){
            R ca=cosl(aa),sa=sinl(aa),l=x*ca+y*sa;
            R ss=D/(l+sqrtl(l*l+D));
            R X=x+ss*ca,Y=y+ss*sa;
            bb=th+atan2l(Y,X)-aa;
            R h=cot(.5L*(bb-aa)),H=cot(.5L*(b0-aa));
            R t=(p-z)*sinl(bb)/sinl(bb-aa);
            R F=t-h+H;
            if(fabsl(F)<2e-19L)break;
            R ds=ss*(x*sa-y*ca)/(l+ss);
            R db=(X*(ds*sa+ss*ca)-Y*(ds*ca-ss*sa))/(X*X+Y*Y)-1;
            R df=t*(db*cot(bb)-(db-1)*cot(bb-aa))
                 +.5L*((1+h*h)*(db-1)+(1+H*H));
            aa-=F/df;
        }
        a[i]=aa;b[i]=bb;
    }
    R right(R beta){
        end_geometry(beta);
        R start=hypotl(1,u);
        b[n]=bstar;
        for(int i=0;i<=k;i++){
            R x=R(i)/(k-4+.4L+.16L+.064L+.0256L);
            if(i>k-4)x=(k-4+.4L*(1-powl(.4L,i-k+4))/.6L)/(k-4+.4L+.16L+.064L+.0256L);
            q[n+1+i]=start+(qC-start)*x*(.72L+.28L*x);
        }
        q[n+k+1]=qC;
        for(int i=n+1;i<=n+k;i++)forward(i);
        return b[n+k]-beta;
    }
    R compute(){
        R z=1.391L,p=1.3911L,g=right(p);
        for(int i=0;i<8;i++){
            R f=right(z);
            if(fabsl(f)<1e-17L) break;
            R next=z-f*(z-p)/(f-g);p=z;g=f;z=next;
        }
        R err=right(z);
        if(!(fabsl(err)<2e-14L))throw runtime_error("terminal mismatch");
        left();
        return z;
    }
};
int main(int argc,char**argv){
    ifstream seed("tail.txt");
    seed>>u;
    for(R x;seed>>x;)tail.push_back(x);
    if(tail.size()!=3216)throw runtime_error("tail.txt");
    tail.back()=bstar=pi/2+atanl(u);
    int n=argc>1?atoi(argv[1]):184000,k=argc>2?atoi(argv[2]):138000;
    R stretch=argc>3?strtold(argv[3],nullptr):1e-8L;
    Fan g(n,k);
    R beta=g.compute();
    List angle={-pi+2*atanl(u)};
    for(int i=0;i<=n+k;i++){angle.push_back(g.a[i]);angle.push_back(g.b[i]);}
    int r=angle.size();
    angle.push_back(-beta);angle.push_back(g.br);
    for(R x:tail)angle.push_back(x);
    int m=angle.size();
    List h(m),L(m);vector<Point>d(m),V(m),w(m);
    for(int i=0;i<m;i++){
        h[i]=cot((angle[(i+1)%m]-angle[i])/2);
        d[i]=ray(angle[i]);
        w[i]=h[i]*d[i]+J(d[i]);
    }
    R len=0,slack=1,minL=1;
    Point v={0,0};
    for(int i=0;i<m;i++){
        R z=.5L*(h[i]+h[(i+m-1)%m]);
        L[i]=fabsl(z);
        if(i>0&&i<r){
            int j=(i-1)/2;
            R ds=(g.q[j+1]-g.q[j])/sinl(g.b[j]-g.a[j]);
            L[i]=i%2?ds*sinl(g.b[j])-z:z-ds*sinl(g.a[j]);
        }
        if(i==r)L[i]+=g.delta;
        L[i]*=1+stretch;
        slack=min(slack,L[i]-fabsl(z));
        minL=min(minL,L[i]);
        v=v+L[i]*d[i];V[i]=v;len+=L[i];
    }
    R gap=1;
    auto check=[&](int i,int j,int sign){
        R z=sign*cross(w[i],V[j]-V[i])-.5L*fabsl(cross(w[i],w[j]));
        gap=min(gap,z);
    };
    for(int j=1;j<m;j++)check(0,j,1);
    for(int j=0;j<r-1;j++)check(r-1,j,1);
    for(int j=1;j<r-1;j+=2)check(j,r,-1);
    cerr<<setprecision(20)<<"m="<<m<<" r="<<r<<" L="<<len<<" beta="<<beta<<" closure="<<v.x<<","<<v.y
        <<" gap="<<gap<<" minL="<<minL<<" short="<<slack<<endl;
    if(argc<5)return 0;
    ofstream f(argv[4]);f<<"m,r,D,i,T_i,A_i\n";
    const R D=1e20L;
    f<<fixed<<setprecision(0);
    Point x0=d[0];
    for(int i=0;i<m;i++){
        R X=dot(x0,d[i]),Y=cross(x0,d[i]);
        int sign=i==0?1:i==m-1?-1:X>=0?1:-1;
        R T=Y/(1+X*sign);
        f<<m<<","<<r<<",100000000000000000000,"<<i<<","<<T*D<<",";
        if(!i||i==m-1)f<<0;else f<<sign*L[i]*D/(1+T*T);
        f<<"\n";
    }
}
