// Exact certificate for a folded paper Moebius band. C++17 and GMP.
// g++ -std=c++17 -O3 verify.cpp -lgmpxx -lgmp -o verify
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <climits>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Z=mpz_class;
void check(bool ok,const char* what){
    if(!ok) throw runtime_error(what);
}
struct P{ Z x,y; };
P operator+(const P&a,const P&b){return {a.x+b.x,a.y+b.y};}
P operator-(const P&a,const P&b){return {a.x-b.x,a.y-b.y};}
P operator*(const Z&t,const P&a){return {t*a.x,t*a.y};}
Z det(const P&a,const P&b){return a.x*b.y-a.y*b.x;}
Z dot(const P&a,const P&b){return a.x*b.x+a.y*b.y;}
Z norm1(const P&a){return abs(a.x)+abs(a.y);}
struct Fold {P w;Z h,c;};          // crease vector w/c, slope h/c
struct Data {
    int m=0,r=0;
    Z D,G,total;
    vector<int> z;
    vector<P> V;                    // V[i] = G V_i
    vector<Fold> f;
    const Z gapScale=Z("1000000000000000000"); // strict lower bound 10^-18
    int next(int i) const{return i+1==m?0:i+1;}
    int prev(int i) const{return i==0?m-1:i-1;}
    void read(istream& stream){
        string line;
        check(bool(getline(stream,line)),"missing header");
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        check(line=="m,r,D,i,T_i,A_i","header");
        vector<P> t;
        vector<Z> len;
        while(getline(stream,line)){
            if(!line.empty()&&line.back()=='\r')line.pop_back();
            size_t pos=0;
            array<Z,6> a;
            for(int j=0;j<6;j++){
                size_t end=line.find(',',pos);
                check((end==string::npos)==(j==5),"column count");
                string s=line.substr(pos,end-pos);
                check(!s.empty()&&s.find_first_not_of("0123456789-")==string::npos,
                      "non-integer field");
                a[j]=Z(s,10);
                pos=end+1;
            }
            int i=int(t.size());
            if(!i){
                check(a[0]>4&&a[0]<=5000000&&a[1]>1&&a[1]<a[0]-1&&a[2]>0,
                      "size");
                m=a[0].get_si(); r=a[1].get_si(); D=a[2];
                check(m%2==1&&r%2==1,"parities");
                t.reserve(m);len.reserve(m);
            }
            check(i<m&&a[0]==m&&a[1]==r&&a[2]==D&&a[3]==i,"row index");
            check((a[5]==0)==(i==0||i==m-1),"length field");
            t.push_back(i==0||a[5]>0?P{D,a[4]}:P{a[4],D});
            len.push_back(abs(a[5]));
        }
        check(m>=5&&int(t.size())==m&&stream.eof(),"missing rows");
        z.resize(m);z[0]=0;
        for(int i=1;i<m;i++)z[i]=(i<r?m-i-1:i==r?m-1:m-i);
        vector<int> order=z;
        sort(order.begin(),order.end());
        for(int i=0;i<m;i++)check(order[i]==i,"levels");

        // t_i=(a,b) encodes (a^2-b^2,2ab)/(a^2+b^2).
        auto unit_num=[&](int i){
            const auto &[a,b]=t[i];
            return P{a*a-b*b,2*a*b};
        };
        P sum;
        f.resize(m);
        for(int i=0;i<m;i++){
            auto &a=t[i],&b=t[next(i)];
            Z c=det(a,b),h=dot(a,b);
            check(c!=0&&h!=0,"adjacent directions");
            int sign=sgn(c);
            f[i]={sign*P{a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x},sign*h,abs(c)};
            check(abs(h)<2*abs(c),"slope bound");
            sum=sum-len[i]*unit_num(i);
        }
        // One common denominator G for vertices, side lengths and total length.
        P a=unit_num(0),b=unit_num(m-1);
        Z H=det(a,b);
        check(H!=0,"closure determinant");
        G=D*D*D*abs(H);
        len[0]=sgn(H)*det(sum,b);
        len[m-1]=sgn(H)*det(a,sum);
        V.resize(m+1);
        total=0;
        for(int i=0;i<m;i++){
            Z p=(i==0||i==m-1)?len[i]:Z(len[i]*abs(H));
            check(p>0,"nonpositive length");
            V[i+1]=V[i]+p*unit_num(i);
            Z ell=p*dot(t[i],t[i]);
            total+=ell;
            const auto &g=f[prev(i)],&j=f[i];
            check((2*ell*g.c*j.c-G*abs(g.h*j.c+j.h*g.c))*gapScale
                      >2*G*g.c*j.c,"short trapezoid side");
        }
        check(norm1(V[m])==0,"closure");
        cout<<"panels "<<m<<", top "<<r<<", D "<<D<<"\n";
        cout<<"all short sides > 1/"<<gapScale<<", all |h_i| < 2"<<endl;
    }
    // Both endpoints of c_j must be on the chosen side of line c_i.
    void separate(int i,int j,int sign)const{
        const auto &a=f[i],&b=f[j];
        P v=V[j+1]-V[i+1];
        Z num=2*sign*b.c*det(a.w,v)-G*abs(det(a.w,b.w));
        if(!(num*gapScale>2*G*b.c*norm1(a.w))){
            cerr<<"separating pair "<<i<<" "<<j<<" sign "<<sign
                <<"\n";
            throw runtime_error("crease separation");
        }
    }
    void verify_gaps()const{
        for(int j=1;j<m;j++)separate(0,j,1);
        for(int j=0;j<r-1;j++)separate(r-1,j,1);
        for(int j=1;j<r-1;j+=2)separate(j,r,-1);
        cout<<"strict supporting-line inequalities "<<(m-1)+(r-1)+(r-1)/2
            <<", each gap > 1/"<<gapScale<<endl;
    }
};
struct Edge {
    P p,v;                    // projected endpoints p/A, (p+v)/A, scaled by a common factor
    Z A;
    int z,dz;
};
struct Box {
    long l,r,b,t;
    int id;
};
// Closed bounding boxes on an integer grid. Flooring is monotone, so
// disjoint grid intervals certify disjoint original coordinate intervals.
long floor_ratio(const Z&num,const Z&den){
    Z q;
    mpz_fdiv_q(q.get_mpz_t(),num.get_mpz_t(),den.get_mpz_t());
    check(q.fits_slong_p(),"bounding box range");
    return q.get_si();
}
Box bounds(const Edge&e,const Z&scale,int id){
    const Z grid=Z("10000000000000");
    Z d=scale*e.A;
    long x=floor_ratio(grid*e.p.x,d),y=floor_ratio(grid*e.p.y,d);
    long X=floor_ratio(grid*(e.p.x+e.v.x),d),Y=floor_ratio(grid*(e.p.y+e.v.y),d);
    return {min(x,X),max(x,X),min(y,Y),max(y,Y),id};
}
// Sorted by left endpoint. Each tree node stores the largest right endpoint.
struct Index{
    vector<Box> boxes;
    vector<long> right;
    long build(int node,int i,int j){
        int mid=(i+j)/2;
        if(i+1==j)return right[node]=boxes[i].r;
        return right[node]=max(build(2*node,i,mid),build(2*node+1,mid,j));
    }
    void finish(){
        sort(boxes.begin(),boxes.end(),[](const Box&a,const Box&b){return a.l<b.l;});
        right.resize(4*boxes.size());
        build(1,0,int(boxes.size()));
    }
    template<class Callback>
    void visit(const Box&q,const Callback &test,int node=1,int i=0,int j=-1)const{
        if(j<0)j=int(boxes.size());
        if(q.r<boxes[i].l||q.l>right[node])return;
        if(i+1==j){
            const Box &s=boxes[i];
            if(q.t>=s.b&&q.b<=s.t)test(s.id);
            return;
        }
        visit(q,test,node*2,i,(i+j)/2);
        visit(q,test,node*2+1,(i+j)/2,j);
    }
};
// Sign of det(projected directions) times the interpolated height difference.
// Zero means that the closed projected segments are disjoint.
int crossing(const Edge&a,const Edge&b){
    P r=a.A*b.p-b.A*a.p;
    Z det_uv=det(a.v,b.v);
    if(det_uv==0){
        if(det(r,a.v)!=0)return 0;
        for(bool x:{false,true}){
            Z u=b.A*(x?a.v.x:a.v.y),v=a.A*(x?b.v.x:b.v.y),q=(x?r.x:r.y);
            Z end=q+v;
            if(max(Z(0),u)<min(q,end)||max(q,end)<min(Z(0),u))return 0;
        }
        throw runtime_error("collinear contact");
    }
    Z X=det(r,b.v),Y=det(r,a.v),U=b.A*det_uv,V=a.A*det_uv;
    if(X<min(Z(0),U)||X>max(Z(0),U)||Y<min(Z(0),V)||Y>max(Z(0),V))return 0;
    check(X!=0&&X!=U&&Y!=0&&Y!=V,"vertex on projected segment");
    Z value=(a.z-b.z)*a.A*b.A*det_uv + a.dz*X*a.A - b.dz*Y*b.A;
    check(value!=0,"same height");
    return sgn(value);
}
void verify_core(const Data&d){
    auto horizontal=[&](int i){
        return Edge{d.V[i],d.V[i+1]-d.V[i],1,d.z[i],0};
    };
    Index ix;
    for(int i=0;i<d.m;i++)ix.boxes.push_back(bounds(horizontal(i),d.G,i));
    ix.finish();
    long long count=0;
    for(const Box&q:ix.boxes){
        int i=q.id;
        ix.visit(q,[&](int j){
            if(j<=i+1||j-i==d.m-1)return;
            int c=crossing(horizontal(i),horizontal(j));
            if(c){cout<<"core crossing "<<i<<" "<<j<<" sign "<<c<<"\n";count++;}
        });
    }
    check(count==1,"core crossing count");
}
void verify_link(const Data&d){
    // Projection (x-z/H, y-3z/H), with coordinates scaled by H*G.
    const Z H("1000000000000037"),scale=H*d.G;
    auto project=[&](const P&p,int z,const Z&M)->P{
        return H*p-(M*d.G)*P{z,3*z};
    };
    auto core=[&](int k){
        int i=k/2,j=d.next(i),h=i+(k%2),z=d.z[i],w=(k%2?d.z[j]:z);
        P p=project(d.V[h],z,1),q=project(d.V[i+1],w,1);
        return Edge{p,q-p,1,z,w-z};
    };
    Index ix;
    for(int k=0;k<2*d.m;k++){
        Edge a=core(k);
        check(norm1(a.v)!=0,"core projection collapsed");
        ix.boxes.push_back(bounds(a,scale,k));
    }
    ix.finish();
    long long pos=0,neg=0;
    auto test=[&](const Edge&b){
        check(norm1(b.v)!=0,"boundary projection collapsed");
        ix.visit(bounds(b,scale,-1),[&](int j){
            int sign=crossing(core(j),b);
            if(sign>0)pos++;
            if(sign<0)neg++;
        });
    };
    for(int k=0;k<2*d.m;k++){
        int i=k%d.m,j=d.prev(i),s=k%2?-1:1,z=d.z[i],w=d.z[d.next(i)];
        const auto &a=d.f[j],&b=d.f[i];
        Z M=2*a.c*b.c;
        P start=M*d.V[i]+(s*b.c*d.G)*a.w;
        P stop=M*d.V[i+1]-(s*a.c*d.G)*b.w;
        P p=project(start,z,M),q=project(stop,z,M),r=project(stop,w,M);
        test({p,q-p,M,z,0});
        test({q,r-q,M,z,w-z});
    }
    cout<<"mixed signs +"<<pos<<" -"<<neg<<", |lk| = "<<abs(pos-neg)/2<<endl;
    check(abs(pos-neg)==6,"absolute linking number");
}
int main(int argc,char**argv){
    try {
        ios::sync_with_stdio(false);
        cin.tie(nullptr);
        Data d;
        if(argc==1)d.read(cin);
        else {ifstream source(argv[1]);d.read(source);}
        d.verify_gaps();
        verify_core(d);
        verify_link(d);
        // With w=1/B, the smooth aspect ratio is at most
        // (B*total + m*G) / ((B-4m)*G).
        const Z B("1000000000000000000000000000000");
        const Z scale("1000000000000000000");
        const Z target("2783721477645458196");
        Z num=B*d.total+d.m*d.G;
        Z den=(B-4*d.m)*d.G;
        check(B>8*d.m&&B>9*d.gapScale,"smoothing margin");
        cout<<"floor(10^18 * flat) "<<(scale*d.total/d.G)<<"\n";
        cout<<"floor(10^18 * smooth upper bound) "<<(scale*num/den)<<"\n";
        check(scale*num<target*den,"upper bound");
        cout<<"PASS"<<endl;
    } catch(const exception&ex){
        cerr<<"FAILED: "<<ex.what()<<"\n";
        return 1;
    }
}
