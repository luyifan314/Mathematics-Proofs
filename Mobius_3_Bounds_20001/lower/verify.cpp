// Mobius lower bound. Companion to the Chinese proof in this directory.
// Compile with GCC 12 or later, for example:
// g++ -std=c++17 -O3 -fopenmp verify.cpp -o verify
// All geometrical lengths are scaled by S. No random sampling.
// Lower bounds on radii and upper bounds on squared distances suffice.
// The sole floating-point operation proposes a floor square root.
// Its answer is corrected by integer comparisons.
//
// Naming in the proof: D here is the upper bound on boundary diameter,
// not the point D. W is the 128-bit integer type. Box.h is the parameter h.
// All parameters in the boxes range over real intervals, including endpoints.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <atomic>
#include <vector>
#include <cassert>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I S=1000000, Q=S*S;
constexpr I L=2000100;
I M,D;
inline I sq(I x){return x*x;}
inline I pos(I x){return max(x,0LL);}
inline I root(I x){
  if(x<=0)return 0;
  I y=(I)sqrt((double)x);
  while(y*y>x)--y;
  while((y+1)*(y+1)<=x)++y;
  return y;
}
inline I up(I x){return x<=0?0:root(x-1)+1;}
inline I cd(I a,I b){return (a+b-1)/b;} // a>=0
inline I fl(I a,I b){return a>=0?a/b:-cd(-a,b);}
inline I cu(I a,I b){return -fl(-a,b);}
struct Range{
  I l,r;
  I len() const {return r-l;}
  bool clip(I a,I b){
    l=max(l,a);
    r=min(r,b);
    return l<=r;
  }
};
struct Rads{I r,e;};
// Side length squared upper bounds. Strict copositivity by pivoting on one row.
bool tri(I a,I b,I c,I ab,I ac,I bc){
  if(min(a,min(b,c))<=0||sq(a+b)<=ab||sq(a+c)<=ac||sq(b+c)<=bc)return false;
  I A=2*a*a,B=2*b*b,C=2*c*c,x=a*a+b*b-ab,y=a*a+c*c-ac,z=b*b+c*c-bc;
  if(x>=0&&y>=0)return true;
  if(x>=0&&z>=0)return true;
  if(y>=0&&z>=0)return true;
  if(x>=0){swap(A,C);swap(x,z);}else if(y>=0){swap(A,B);swap(y,z);}
  // x,y negative
  W r=(W)A*z-(W)x*y;
  if(r>=0)return true;
  // det>0
  return (W)A*(B*(W)C-z*(W)z)+(W)x*(y*(W)z-x*(W)C)+(W)y*(x*(W)z-y*(W)B)>0;
}
// Candidate centers for the optional fan in the proof. Integer approximations
// in this section are NOT acceptance tests. Only valid() accepts a center.
struct Pt{I x,y;};
struct Disk{Range x;I y,r;};
I mid(Range x){return (x.l+x.r)/2;}
I far2(I x,I y,Disk a){
  return max(sq(x-a.x.l),sq(x-a.x.r))+sq(y-a.y);
}
bool fan(Disk *p,int n,I *sides,I delta){
  if(delta<1000)return false;
  Pt g[4];
  I cx=0,cy=0;
  for(int i=0;i<n;i++){
    auto a=p[i],b=p[(i+1)%n];
    if(sq(a.r+b.r)<=sides[i])return false;
    I dx=mid(b.x)-mid(a.x),dy=b.y-a.y,d=dx*dx+dy*dy;
    if(d<Q/10000)return false;
    I f=(I)((W)S*(d+sq(a.r)-sq(b.r))/(2*d));
    I height=root((I)((W)sq(a.r)*Q/d)-sq(f));
    g[i]={mid(a.x)+(f*dx-height*dy)/S, a.y+(f*dy+height*dx)/S};
    cx+=g[i].x;cy+=g[i].y;
  }
  auto valid=[&](I x,I y){
    if(y<=0||y>=S||x*S<=p[0].x.r*(S-y)||x*S>=p[n-2].x.l*(S-y))return false;
    I dd[4];
    for(int i=0;i<n;i++)dd[i]=far2(x,y,p[i]);
    for(int i=0;i<n;i++){
      int j=(i+1)%n;
      if(!tri(p[i].r,p[j].r,delta,sides[i],dd[i],dd[j]))return false;
    }
    return true;
  };
  if(valid(cx/n,cy/n))return true;
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)
    if(valid((g[i].x+g[j].x)/2,(g[i].y+g[j].y)/2))return true;
  return false;
}
Range negR(Range t){return {-t.r,-t.l};}

// Lower bounds at the vertex A and at E for the half-plane opposite A.
// The symmetric call interchanges A with B. Nonpositive radii are discarded.
struct Dual{
  Range y,v; // y horizontal offset, v horizontal displacement of internal edge
  I dwell,hi,dlo,dhi;
  I al,ar,bl,br;
  void init(Range Y,Range V,I a,I A,I b,I B){
    al=a;ar=A;bl=b;br=B;y=Y;v=V;
    dwell=max(Q+sq(v.r),sq(L-v.l));
    dlo=root(sq(bl)+sq(y.l));dhi=up(sq(br)+sq(y.r));
    hi=sq(L-v.l)-sq(bl)-sq(y.l);
  }
  Rads calc(I t){
    I norm=up(Q+sq(t)),r=cd(up(dwell+ (I)(((W)dwell*sq(t)+Q-1)/Q)-sq(dlo)),2);
    I R=(al*bl)/dhi+fl(t*(dlo/2-cd(ar*y.r,dlo)),S)-r;
    // h_E monotone if 2*r*(1+t)<=dlo
    I E=(bl*y.l)/dhi+fl(t*((bl*bl)/dhi-cd(dhi,2)),S)-r;
    if(2*r*(S+t)>dlo*S) E=0;
    return {pos(fl(R*S,norm)),pos(fl(E*S,norm))};
  }
};
// In coordinates based at A and measured upward from E, bound
// the support Y + t*(X-x) of the arc AE. Exchange A and B for EB.
struct Cap{
  Range x;I w,h,a,A,k,bs,sl,lim;
 I m,ml,hr,wlo;
 bool enough(I d0,I d1,I t0,I t1)const{
   if((W)4*d0*d1>(W)sq(D)*sl)return true;
   if(!d0||!d1||4*(W)d0*d1<=(W)Q*sl)return false;
   const int bins=10;
   for(I j=0;j<bins;j++){
     I ell=min(sq(D),Q+max(sq(h+t0-cd((j+1)*m,bins)),sq(hr+t1-j*ml/bins)));
     if((W)4*d0*d1>(W)ell*sl)continue;
     I r=(j*d1>=(bins-j)*d0)?j:((j+1)*d1<=(bins-j-1)*d0?j+1:-1);
     if(r<0)return false;
     W xx=(W)(bins-r)*d0+(W)r*d1;
     if(xx*xx<=(W)r*(bins-r)*ell*sl)return false;
   }
   return true;
 }
  I lohi[66]; // i=0: global. i=1..65: X >= (i-16)/50.
  void init(Range X,I W0,I H,I al,I ar,I K,I b,I delta){
    x=X;w=W0;h=H;a=al;A=ar;k=pos(K);bs=b;sl=delta;lim=cd(up(w*w-x.l*x.l),2);
  }
  // Exclusion using the product of the two squared-distance deficits.
  // At height >= Y the ellipse gives X_actual >= (x.l-give)/2.
  I bound(I X,I old){
    I hi=old,lo=0;
    bool first=true;
    while(hi-lo>85){
      I Y=first?hi-60:(hi+lo)/2;
      first=false;
      I den=w*w-x.l*x.l;
      I give=den>0?up((I)(((W)w*w*pos(den-4*Y*Y)+den-1)/den)):0;
      I xx=max(X,fl(x.l-give,2));
      I t=root(Y*Y+sq(xx>0?xx:0));
      I d0=max(0LL,h*root(Y*Y+xx*xx)+(xx<0?A:a)*xx),d1=max(0LL,bs*Y-k*pos(w-t));
      if(enough(d0,d1,t,w-Y))hi=Y;else lo=Y;
    }
    return hi;
  }
  // If the height at and after paper time s is <=z then the
  // entire arc is below max(z,(s+z)/2) by unit speed.
  I zmin=0,latest=0;
  void setPeak(I z){
    zmin=z;latest=turn(z)-z;
  }
  I abscissa(I t,I i)const{
    if(!zmin||t<=latest)return t;
    I y=min(lohi[0],lohi[i]);
    if(y>=2*zmin)return t;
    return max(latest,up(sq(t)-sq(2*zmin-y)));
  }
  I fall[120],posfall[120];
  int nf;
  I turn(I Z)const{
    I best=w;
    for(int i=0;i<nf;i++)if(fall[i]<Z)
      best=min(best,posfall[i]+fall[i]);
    return best;
  }
  void descent(){
    nf=0;
    I peak=lohi[0];
    for(I s=peak;s<2*peak&&s<w;s+=10000){
      I len=w-s,lo=0,hi=min(peak,len);
      while(hi-lo>50){
        I z=(hi+lo)/2;
        I xx=x.l-up(sq(len)-sq(z));
        I d0=pos(h*s+(xx<0?A:a)*xx),d1=pos(bs*z-k*len);
        if(enough(d0,d1,s,w-z))hi=z;else lo=z;
      }
      if(nf<120){fall[nf]=hi;posfall[nf++]=s;}
      peak=min(peak,max(hi,cd(s+hi,2)));
    }
    lohi[0]=peak;
  }
  void compute(int n=1){
    lohi[0]=bound(-2*S,lim);descent();
    for(int i=1;i<n;i++)lohi[i]=bound((i-16)*S/50,lohi[i-1]);
  }
  I limited(I t,I peak)const{
     I r=0;
     for(int i=0;i<=65;i++){
       I top=min(2*(i-15)*S/50-2*x.l,w-x.l);
       r=max(r,min(lohi[i],peak)+cu(t*top,2*S));
       if(2*(i-15)*S/50>=w+x.r)break;
     }
     return r;
  }
  I supCache[101];
  I sup(I t){return supCache[50+t/10000];}
  void cache(){for(I t=-500000;t<=500000;t+=20000)supCache[50+t/10000]=sup0(t);}
  I sup0(I t){
    I r=lohi[0]+cu(t>0?t*(w-x.l):-t*(w+x.r),2*S);
    if(t>0){
      r=0;
      for(int i=0;i<=65;i++){
        I top=min(2*(i-15)*S/50-2*x.l,w-x.l);
        r=max(r,lohi[i]+cu(t*top,2*S));
        if(2*(i-15)*S/50>=w+x.r)break;
      }
    }
    I f=cd(up(sq(w)-sq(x.l)+ (I)(((W)t*t*w*w+Q-1)/Q))+cu(-t*(t>0?x.l:x.r),S),2);
    return min(r,f);
  }
};
// The diagonal AD of length n has endpoints A and D.
// x is the projected horizontal length of AD, u its paper offset.
// m=h+u is the length along BD. delta=n^2-d^2, Delta=m^2-|BD|^2.
// Returns an upper bound on q(Z) above AD towards B.
I diag(Range x,Range u,I m,I al,I ar,I bl,I br,I Delta) {
 I d2=sq(bl)+sq(x.l),dmax=up(sq(br)+sq(x.r));
 I delta=pos(Q+sq(u.r)-d2);
 I height=al*bl/dmax;
 I baryhi=cd(ar*x.r*S,d2),barylo=al*x.l*S/sq(dmax);
 I base=cd(max(baryhi,S-barylo)*delta,S);
 // -z*Delta+z*D(B,R) <= Delta^2/(m+d_BD)^2
 I dif=cd(Delta,m+S);
 base+=dif*dif;
 I lo=0,hi=cd(up(delta),2);
 if(Delta>Q/10)return hi;
 while(hi-lo>50){
  I t=(hi+lo)/2;
  // U = 4*(2m-t)^3/(27*t*(2m)^2)
  I den=27*t;
  I top=2*m-t;
  I v=(I)(((W)4*top*top*top*S)/((W)den*sq(2*m)))+1;
  I coeff=cd(sq(D),S);
  if(2*t<=u.l){
    I ratio=cd(m*m*S,4*u.l*u.l);
    // coeff / S times v / S, bounds both l<=u and l>=u
    coeff=min(coeff,max(cd(Q+sq(u.r-2*t),S),cd(ratio*S,v)));
  }
  I need=2*height*t-base;
  if(need>0&&(W)need*need>(W)4*coeff*v*Delta)hi=t;
  else lo=t;
 }
 return hi;
}

// If the arc AE reaches height peak above E, the diagonal AD cannot
// approach B as closely. See the reflected-endpoint inequalities.
// a describes the opposite arc BD before applying any improvement.
I highDiag(const Cap& arc,Dual a,Range x,Range u,Range h,Range v,I k,I w,I Hhi,I peak,I q,int bins){
 if(peak*2>a.bl||!peak||bins%2)return q;
 I m=L-v.l,ml=L-v.r;
 I delta=pos(Q+sq(u.r)-sq(a.bl)-sq(x.l));
 I ay=a.al*a.y.l, da1=ay-h.r*m;
 I extra=cd(a.hi,S);
 I da2=a.ar*a.y.r+(I)(((W)a.ar*a.y.r*extra*S)/(sq(a.dlo)))+1-h.l*ml;
 I turn=arc.turn(peak);
 I hA=cd(a.ar*Hhi,root(sq(Hhi)+sq(a.y.l)));
 I deltaMin=pos(sq(ml)-sq(a.y.r)-sq(Hhi));
 I gain=(I)(((W)ay*deltaMin)/(sq(Hhi)+sq(a.y.r)));
 auto avoid=[&](I target){
  for(I j=0;j<bins;j++){
   I mx=j*2<bins?j+1:j;
   I needed=delta-sq(target*bins)/(mx*(bins-mx));
   if(needed<0)continue;
   I pp=target*bins/(2*(bins-j));
   if(pp>w)continue;
   auto bound=[&](I p,I ph){
     I tail=w-p;
     I later=4*peak*(a.bl-peak)-2*pos(a.br-2*peak+k)*tail;
     I before=min(2*a.bl,4*peak*(bins-j-1)/(j+1))*pos(peak-cd(pos(k)*tail,a.bl));
     later=max(later,2*a.bl*pos(2*peak-turn+p)-2*pos(k)*tail);
     before=max(before,2*a.bl*pos(2*peak-ph)-2*pos(k)*tail);
     if(p+peak>turn)return before;
     if(ph<peak)return pos(later);
     return pos(min(before,later));
   };
   if(bound(pp,w)>needed)continue;
   if(!j)return false;
   for(I i=0;i<bins;i++){
     I p=pp+(w-pp)*i/bins, ph=pp+cd((w-pp)*(i+1),bins);
     I W0=bound(p,ph);
     if(W0>needed)continue;
     I gh=min(m,cd(ph*(bins-j),j)),gl=max(target*bins/(2*(j+1)),p*(bins-j-1)/(j+1));
     if(gl>gh)continue;
     I zlo=max(-S,S-cd(2*gh*S,ml)),zhi=S-2*gl*S/m;
     I d0=da1+min(fl(zlo*(zlo<0?da2:da1),S),fl(zhi*(zhi<0?da2:da1),S));
     I sigmin=max({0LL,zlo,-zhi});
     I dvmax=cd(up((I)(((W)(Q-sq(sigmin))*a.hi+Q-1)/Q)),2);
     I V=pos(d0+fl(pos(zlo)*gain,S)-2*hA*dvmax);
     if(V+W0<=needed)return false;
   }
  }
  return true;
 };
 I lo=0,hi=q;
 while(hi-lo>(bins>48?200:1800)){
   I t=(lo+hi)/2;
   if(avoid(t))hi=t;
   else lo=t;
 }
 return hi;
}

// Improved diagonal bound from the ball about the weighted endpoints of BD.
I combo(Dual a,Range x,Range u,I w,I Hhi,I q,int n){
 if(a.hi>Q/3||q<80000)return q;
 I m=L-a.v.l, ml=L-a.v.r;
 I d2=sq(a.bl)+sq(x.l), du=sq(Hhi)+sq(x.r);
 I delta=pos(Q+sq(u.r)-d2);
 I height=a.al*a.bl/up(sq(a.bl)+sq(x.r));
 I tlo=a.al*x.l*S/du,thi=cd(a.ar*x.r*S,d2);
 if(thi>S)return q;
 I hd=cd(a.ar*Hhi,root(sq(Hhi)+sq(a.y.l)));
 I ulo=a.al*a.y.l*S/(sq(Hhi)+sq(a.y.r)),uhi=min(S,cd(a.ar*a.y.r*S,sq(a.dlo)));
 I best=0;
 for(int j=0;j<n;j++){
   I gl=(n-j-1)*ml/n,gh=cd((n-j)*m,n);
   I m1=2*gh;
   if(m1<=best)continue;
   I mf=2*j<n?j+1:j;
   I err=up(cd(mf*(n-mf)*a.hi,n*n));
   auto daAt=[&](I j){
     I c=j*S-(2*j-n)*(2*j>n?ulo:uhi);
     return (j*delta-(I)(((W)c*a.hi+S-1)/S))/n-2*hd*err;
   };
   I da=pos(min(daAt(j),daAt(j+1)));
   I lo=best,hi=min({m1,q,cd(up(delta-da),2)});
   if(hi<=lo)continue;
   if(j==n-1){best=hi;continue;}
   I ztop=min(cd(w*S,w+gl),S-gl*S/(M+u.r));
   // An alternative center on BD. alpha = (f-lambda)/(1-lambda).
   auto pairTest=[&](I z0,I z1,I target){
     I Z[2]={z0,z1}, U[2],V[2],C[2];
     for(int i=0;i<2;i++){
        I z=Z[i];
        U[i]=fl(u.l*(S-z),S)-gh;
        V[i]=up(sq(S-z)+max(sq(U[i]),sq(cd(u.r*(S-z),S)-gl)));
        C[i]=cd(cd((S-z)*thi,S)*delta+cd(z*(S-tlo),S)*(delta-da),S);
     }
     for(I a0:{0,100000,200000,50000,300000,150000,400000}){
        if(a0*n>j*S)continue;
        I km=cd(a0*m,S),kmlo=a0*ml/S;
        I mul=(j+1)*S-n*a0;
        I factor2=sq(km)+(I)(((W)a.hi*mul+S*(n-1-j)-1)/(S*(n-1-j)));
        I factor=up(factor2);
        I rmax=a0?cd(factor*(n-j)*S,n*(S-a0)):err;
        bool ok=true;
        for(int i=0;i<2;i++){
           I z=Z[i];
           I correction=factor ? min(z*a.hi/S,(I)(((W)(S-z)*(j*S-n*a0)*a.hi)/((W)S*(n-j)*factor))) : 0;
           I err2=cd(n*sq(pos(rmax-S+z)),n-1-j);
           if(C[i]+2*V[i]*factor-2*U[i]*(U[i]<0?km:kmlo)-correction+err2>2*height*target){
             ok=false;break;
           }
        }
        if(ok)return true;
     }
     return false;
   };
   while(hi-lo>(n>80?300:1500)){
      I t=(hi+lo)/2;
      if(4*sq(t)>=delta-da){hi=t;continue;}
      I f=up((I)(((W)Q*(delta-da-4*sq(t))+(delta-da)-1)/(delta-da)));
      I z0=max((S-f)/2,t*S/m1),z1=min(ztop,cd(S+f,2));
      if(z0>z1||pairTest(z0,z1,t))hi=t;else lo=t;
   }
   best=hi;
   if(best>=q)return q;
 }
 return best;
}

inline I minspan(I x,I b){return root(x*x+b*b-Q);}
// The two-color test on ADE. If colors A,D are simultaneously absent,
// X-x >= best (horizontal displacement), and each allowed slope s
// gives a lower bound k for X-x+sY. The paper ellipses for Q and Z
// below give incompatible upper bounds. Y is relative to E.
bool sep(Dual g,I cap,I top,I Hhi,Range x,Range u,I len,I bl,I br,Cap &P,Cap &T){
 I dmax=up(sq(Hhi)+sq(g.y.r));
 I ehi=Hhi-bl;
 I lo=pos(g.bl*g.y.l - max(cap,cd(up(g.hi),2))*dmax);
 if(!lo)return false;
 I qmax=up(Q+sq(u.r)-sq(bl));
 I best=0,bestC=0,bestTop=top;
 auto test=[&](I tilt,I ceiling){
  I numer=lo-g.y.r*ceiling;
  if(numer<=0)return;
  I den=Hhi-(tilt>0?tilt*g.y.l:tilt*g.y.r)/S;
  if(tilt<0)den++;
  I val=numer/den;
  if(val>best){best=val;bestC=tilt;bestTop=ceiling;}
 };
 test(0,top);
 for(I tilt=20000;tilt<=500000;tilt+=20000){
  for(I f:{tilt,-tilt})test(f,max(P.sup(f),T.sup(-f)));
 }
 if(!best)return false;
 if(2*best>max(len,qmax)-x.l)return true;
 for(I s=-160000;s<=160000;s+=5000){
  if(s*Hhi>g.y.l*S)continue;
  I k=best+fl(s*(bestTop-cu(bestC*best,S)),S);
  if(s<0)k=best+fl(s*(bestTop-fl(bestC*best,S)),S);
  I q=cd(up(Q+sq(s))*len,S)+cd(pos(-s)*ehi,S)-x.l;
  if(2*k<=q)continue;
  I z=up(Q+sq(u.r)+(I)(((W)(Q+sq(u.r))*sq(s)+Q-1)/Q)-sq(pos(bl-cu(s*(s>0?x.r:x.l),S))))+cu(s*(s>0?br:bl-ehi),S)-x.l;
  if(2*k>z)return true;
 }
 return false;
}
// At q >= target on the outer arc BD, sigma=2s/m-1 lies in [-p,p].
// The two deficits have affine lower bounds in sigma and ell(s) is convex.
I ridge(Dual a,Range x,Range h,Range v,I k,I w,I wlo,I Hhi,I cap,int bins){
 I m=L-v.l,ml=L-v.r;
 I dmax=up(sq(Hhi)+sq(a.y.r));
 I old=cd(up(a.hi),2);
 I lo=cap, hi=old;
 if(lo>=hi||!a.hi)return old;
 I delta=pos(sq(w)-sq(x.l));
 I HA=a.al*a.bl/a.dhi,HE=a.bl*a.y.l/dmax;
 I ay=a.al*a.y.l,bh=sq(a.bl),hm=h.r*m;
 I km=k*(k<0?m:ml);
 I extra=cd(a.hi,S);
 I da1=ay-hm;
 I da2=a.ar*a.y.r+(I)(((W)a.ar*a.y.r*extra*S)/(sq(a.dlo)))+1-h.l*ml;
 I de1=bh+km;
 I de2=a.br*Hhi+(I)(((W)a.br*Hhi*extra*S)/(sq(a.dlo)))+1+k*(k>0?m:ml);
 auto exclude=[&](I q){
  I p=min(S,cd(up((I)(((W)Q*pos(a.hi-4*sq(q))+a.hi-1)/a.hi))*dmax,ml));
  if(2*q*ml<a.hi)p=S-2*q*S/m;
  for(I z:{-p,p}){
   I d0=2*HA*q+da1+fl(z*(z<0?da2:da1),S);
   I d1=2*HE*q+de1+fl(-z*(z>0?de2:de1),S);
   if(min(d0,d1)<=0)return false;
   if((W)d0*d1>(W)(Q+max(sq(h.l-m),sq(h.r+w)))*delta)continue;
   I sl=(S+z)*ml/(2*S),sr=cd((S+z)*m,2*S);
   for(I j=0;j<bins;j++){
    I ell=Q+max(sq(h.l+j*wlo/bins-sr),sq(h.r+cd((j+1)*w,bins)-sl));
    if((W)d0*d1>(W)ell*delta)continue;
    I r=(j*d1>=(bins-j)*d0)?j:( (j+1)*d1<=(bins-j-1)*d0 ? j+1 : -1);
    if(r<0)return false;
    W xx=(W)(bins-r)*d0+(W)r*d1;
    if(xx*xx<=(W)4*r*(bins-r)*ell*delta)return false;
   }
  }
  return true;
 };
 while(hi-lo>300){
  I t=(lo+hi)/2;
  if(exclude(t))hi=t;else lo=t;
 }
 return hi;
}
// On a high arc AE with peak >=peak, use a vertical shift c.
// Can prove q<q0 for all points on BD. No initial clipping by diameter here.
bool highArc(Dual a, Range x,Range h,Range v,I k,I w,I wlo,I Hhi,I peak,I q,int bins){
 I m=L-v.l,ml=L-v.r;
 I dmax=up(sq(Hhi)+sq(a.y.r));
 if(4*sq(q)>a.hi||!a.hi)return true;
 if(bins%2!=0)return false;
 I delta=pos(sq(w)-sq(x.l));
 I HA=a.al*a.bl/a.dhi,HE=a.bl*a.y.l/dmax;
 I ay=a.al*a.y.l,bh=sq(a.bl),hm=h.r*m;
 I km=k*(k<0?m:ml);
 I extra=cd(a.hi,S);
 I da1=ay-hm;
 I da2=a.ar*a.y.r+(I)(((W)a.ar*a.y.r*extra*S)/(sq(a.dlo)))+1-h.l*ml;
 I de1=bh+km;
 I de2=a.br*Hhi+(I)(((W)a.br*Hhi*extra*S)/(sq(a.dlo)))+1+k*(k>0?m:ml);
 I p=min(S,cd(up((I)(((W)Q*pos(a.hi-4*sq(q))+a.hi-1)/a.hi))*dmax,ml));
  if(2*q*ml<a.hi)p=S-2*q*S/m;
 int ns=bins>24?12:4;
 for(int i=0;i<ns;i++){
  I slope=cd(a.y.r*S,root(sq(a.bl)+sq(a.y.r)));
  I gmid=cd((S-(2*i+1-ns)*p/ns)*m,2*S);
  I best=0,tiltY=0,normY=S;
  for(I f:{120000LL,300000LL,600000LL,1000000LL,1700000LL,3000000LL}){
    I norm=up(Q+2*f*slope+sq(f));
    I added=f*q-(norm-S)*gmid;
    if(added>best){best=added;tiltY=f;normY=norm;}
  }
  I d0[2],d1[2],sl[2],sr[2],V[2];
  for(int t=0;t<2;t++){
    I z=(i+t-ns/2)*p/(ns/2);
    d0[t]=2*HA*q+da1+fl(z*(z<0?da2:da1),S);
    d1[t]=2*HE*q+de1+fl(-z*(z>0?de2:de1),S);
    sl[t]=(S+z)*ml/(2*S);sr[t]=cd((S+z)*m,2*S);
    V[t]=a.bl+fl(tiltY*q-normY*cd((S-z)*m,2*S),S);
  }
  for(I j=0;j<bins;j++){
    I ell[2],F[2];
    bool ok=true;
    for(int t=0;t<2;t++){
      ell[t]=Q+max(sq(h.l+j*wlo/bins-sr[t]),sq(h.r+cd((j+1)*w,bins)-sl[t]));
      F[t]=d0[t]+fl((d1[t]-d0[t])*(d1[t]>d0[t]?j:j+1),bins);
      if(d0[t]<=0||d1[t]<=0){ok=false;continue;}
      if((W)d0[t]*d1[t]>(W)ell[t]*delta)continue;
      I r=(j*d1[t]>=(bins-j)*d0[t])?j:((j+1)*d1[t]<=(bins-j-1)*d0[t]?j+1:-1);
      if(r<0){ok=false;continue;}
      W xx=(W)(bins-r)*d0[t]+(W)r*d1[t];
      if(xx*xx<=(W)4*r*(bins-r)*ell[t]*delta)ok=false;
    }
    if(ok)continue;
    // Reflect the endpoint beyond the peak level. For peak after Q
    // the displacement is 2*t*peak, before Q it is 2*(1-t)*(e+peak).
    I uval=delta-4*sq(peak);
    if(uval<0)continue;
    I mx=(j*2<bins)?j+1:j;
    I rnew=cd(mx*(bins-mx)*uval,sq(bins));
    bool good=true;
    for(int t=0;t<2;t++){
      for(int branch=0;branch<2;branch++){
        if(branch==0 && (bins-j)*w<peak*bins)continue;
        if(branch==1 && (j+1)*w<peak*bins)continue;
        I dV=V[t]-peak, c=peak+(branch==1&&dV<0 ? Hhi-a.bl:0);
        for(I l:{j,j+1}){
          I beta=branch==0?l:bins-l;
          I lhs=(bins-l)*d0[t]+l*d1[t]+4*c*dV*beta;
          if(lhs<=0||(W)lhs*lhs<=(W)4*sq(bins)*ell[t]*rnew)good=false;
        }
      }
    }
    if(good)continue;
    // Use both original and reflected endpoint balls.  lambda=k/N.
    // c/N represents a vertical displacement of their weighted center.
    bool branches=true;
    const I N=16;
    for(int b=0;b<2;b++){
      if(b==0 && (bins-j)*w<peak*bins)continue;
      if(b==1 && (j+1)*w<peak*bins)continue;
      bool covered=false;
      for(I k=0;k<=N;k++){
        I L0=fl((N*j-k*bins)*(N*j>k*bins?wlo:w),bins);
        I L1=cu((N*(j+1)-k*bins)*(N*(j+1)<k*bins?wlo:w),bins);
        I rr=max(sq(L0),sq(L1))+k*(N-k)*delta;
        I e[2],sum[2];
        for(int t=0;t<2;t++){
          I u0=h.l+j*wlo/bins-sr[t],u1=h.r+cd((j+1)*w,bins)-sl[t];
          sum[t]=(N-k)*d0[t]+k*d1[t]+2*min({u0*L0,u0*L1,u1*L0,u1*L1});
          e[t]=2*up(ell[t]);
        }
        I cmax=2*(b==0?k:N-k)*peak;
        for(I c:{0LL,cmax,min(N*peak,cmax),cmax/2,cmax/4,3*cmax/4}){
          I rf=rr+c*(c-2*N*peak);
          if(rf>N*N*Q)continue;
          I Rf=up(rf);
          if(rf<0||((sum[0]+2*c*(V[0]-peak)>e[0]*Rf)&&(sum[1]+2*c*(V[1]-peak)>e[1]*Rf))){
            covered=true;break;
          }
        }
        if(covered)break;
      }
      if(!covered){branches=false;break;}
    }
    if(branches)continue;
    I low=2*peak-cd(w*max(j+1,bins-j),bins);
    I rmax=(j*2<bins)?j+1:j;
    I R=cd(rmax*(bins-rmax)*delta,sq(bins));
    for(I c:{50000,100000,175000,250000,350000,500000,700000}){
      I rp=pos(R+sq(c)-2*c*low);
      if(rp>Q)continue; // ensure sqrt(rp) <= 1 <= length of the ruling
      ok=true;
      for(int t=0;t<2;t++){
        I a=F[t]+2*c*(V[t]-low);
        if(a<=0||(W)a*a<=(W)4*ell[t]*rp){ok=false;break;}
      }
      if(ok)break;
    }
    if(!ok)return false;
  }
 }
 return true;
}
// A point on the remaining outer side can be labeled either endpoint color.
// Lower bound for max(g_A,g_B) using Y<=top. If c=y/H and d=x/H,
// weighted sum with weights dBD,dAD = a*(b-Y) -rhoA*dBD-rhoB*dAD.
bool flex(Dual CA,Dual CB,I qA,I qB, I Hhi,I top, I bl,I br,Rads A,Rads B,
          I w,I r,I nu,I nv,Range k,Cap& P,Cap& T){
 I dA=up(sq(Hhi)+sq(CA.y.r)),dB=up(sq(Hhi)+sq(CB.y.r));
 I ra=max(qA,cd(up(CA.hi),2)),rb=max(qB,cd(up(CB.hi),2));
 I c=fl(CA.al*(bl-top)-ra*dA-rb*dB,dA+dB);
 auto radius=[&](Dual g,I rad,I d,Cap &W){
   I ans=c;
   for(I i=1;i<=65;i++){
     I xx=(i-16)*S/50-W.x.l;
     I first=fl(bl*g.y.l-g.y.r*W.lohi[0]-(xx<0?bl:Hhi)*xx-rad*d,d);
     if(first<ans)break;
     I second=fl(CA.al*(bl-W.lohi[i])-ra*dA-rb*dB,dA+dB);
     ans=max(ans,min(first,second));
   }
   return ans;
 };
 auto tryArc=[&](I e,I b,I len, I di,Range k,I lbound,I c){
   if(c<=0)return false;
   if(e<=0||e+b+2*c<=len)return false;
   for(I f:{500000,450000,550000,400000,600000,350000,650000,300000,700000,200000,800000}){
    I p=max(1LL,(len+e-b)/2 + c*(f-500000)/500000);
    if(p>=len || p>=lbound)continue;
    I dd=Q+max(sq(k.l-p),sq(k.r-p));
    if(tri(e,c,bl,sq(p),sq(br),dd)&&tri(b,c,bl,sq(len-p),di,dd))return true;
   }
   return false;
 };
 auto nearEnd=[&](Rads a,Dual g,I rad,I d,Cap &W,I len,I di,Range k){
   if(tri(a.r,bl,a.e,di,sq(len),sq(br)))return true;
   if(a.e<1)return false;
   for(I f:{250000,150000,300000}){
     I e=g.calc(f).e;if(e<10000)continue;
     I nh=up(Q+sq(f)),nl=root(Q+sq(f));
     I lx=(bl*S-f*g.y.r)/cd(nh*d,S),hx=cd(Hhi*S-f*g.y.l,nl*g.dlo/S);
     I hy=cd(g.y.r*S+f*Hhi,nl*g.dlo/S);
     I limit=min(len-a.r+175000,W.x.l);
     for(I p=max(1LL,len-a.r-60000);p<limit;p+=7500){
       I t=len-p,dd=Q+max(sq(k.l-p),sq(k.r-p));
       I mark=max({p-a.e,t-a.r,root(dd)-bl,0LL});
       if(!W.zmin&&(t-W.x.l)*lx>=(e-mark)*S)continue;
       I rad=e+2*S;
       for(I i=0;i<=65;i++){
         I X=(i-15)*S/50;
         I xx=min(W.abscissa(t,i),X)-W.x.l;
         rad=min(rad,e-cu((xx<0?lx:hx)*xx+hy*min(W.lohi[0],W.lohi[i]),S));
         if(rad<=mark||X>=t)break;
       }
       if(rad>mark&&tri(a.e,rad,bl,sq(p),sq(br),dd)&&tri(a.r,rad,bl,sq(t),di,dd))return true;
     }
   }

   for(I p=max(1LL,len-a.r-110000);p<min(len-a.r+180000,W.x.l);p+=7500){
     I t=len-p;
     I dd=Q+max(sq(k.l-p),sq(k.r-p));
     I mark=max({p-a.e,t-a.r,root(dd)-bl,0LL});
     I F=bl*g.y.l-rad*d;
     if(!W.zmin&&F+bl*W.x.l<t*bl+d*mark)continue;
     I bnd=(t-W.x.l)*bl+pos(t-W.x.l)*(Hhi-bl)+g.y.r*W.lohi[0];
     for(I i=0;i<=65;i++){
       I X=(i-15)*S/50;
       I xx=min(W.abscissa(t,i),X)-W.x.l;
       // For X_Q between (i-16)/50 and X
       I ub=(xx<0?bl:Hhi)*xx+g.y.r*min(W.lohi[0],W.lohi[i]);
       if(i==0)bnd=ub;else bnd=max(bnd,ub);
       if(F-bnd<=d*mark||X>=t)break;
     }
     I radius=fl(F-bnd,d);
     if(radius<=mark)continue;
     if(tri(a.e,radius,bl,sq(p),sq(br),dd)&&tri(a.r,radius,bl,sq(t),di,dd))return true;
   }
   return false;
 };
 // A flexible point and the adjacent end E can share either color.
 auto movable=[&](Rads a,Rads b,Dual ga,Dual gb,Cap &P,I len,I opposite,I di,I dj,Range k,I da,I db,I ra,I rb){
   if(!tri(b.r,b.e,bl,sq(opposite),dj,sq(br))||
      !tri(b.r,a.e,bl,sq(opposite),dj,sq(br)))return false;
   struct Tilt{I e,lx,hx,hy;};
   auto info=[&](Dual g,I d,I f)->Tilt{
     I norm=up(Q+sq(f)),nl=root(Q+sq(f));
     return {g.calc(f).e,(bl*S-f*g.y.r)/cd(norm*d,S),
       cd(Hhi*S-f*g.y.l,nl*g.dlo/S),cd(g.y.r*S+f*Hhi,nl*g.dlo/S)};
   };
   Tilt ta[2],tb[6];
   for(int i=0;i<2;i++)ta[i]=info(ga,da,150000+i*100000);
   for(int i=0;i<6;i++)tb[i]=info(gb,db,(i+1)*50000);
   for(I p=max(1LL,len-a.r-130000);p<min(P.x.l,len-a.r+30000);p+=7000){
     I t=len-p;
     I dist=Q+max(sq(k.l-p),sq(k.r-p));
     I need=max({0LL,t-a.r,root(dist)-bl});
     I lo=max(need,p-a.e),hi=min(lo+70000,350000LL);
     auto pair=[&](I e,I r){return tri(e,r,bl,sq(p),sq(br),dist)&&tri(a.r,r,bl,sq(t),di,dist);};
     if(hi<=lo||!pair(a.e,hi))continue;
     while(hi-lo>120){I mid=(lo+hi)/2;
       if(pair(a.e,mid))hi=mid;else lo=mid;
     }
     I Y=min(P.lohi[0],p),X=-p;
     for(int it=0;it<5;it++){
       I num=bl*ga.y.l-da*(ra+hi)-ga.y.r*Y;
       X=max(X,fl(num,num<0?bl:Hhi));
       for(auto u:ta)if(u.e){
         I z=(u.e-hi)*S-u.hy*Y;
         X=max(X,fl(z,z<0?u.lx:u.hx));
       }
       if(X>p||X+P.x.l>t)return true;
       I idx=clamp(16+fl(X+P.x.l,S/50),0LL,65LL);
       I old=Y;
       I xx=max(P.x.l+X,P.x.l-p);
       I d0=P.h*(P.wlo-p)+(xx>=0?P.a:P.A)*xx;
       if(d0>100000000){
         I y0=(I)(((W)sq(D)*P.sl+4*d0-1)/(4*d0));
         Y=min(Y,cd(y0+P.k*p,bl));
       }
       Y=min({Y,P.lohi[idx],up(sq(p)-sq(pos(X))),up(sq(t)-sq(pos(X+P.x.l)))});
       if(Y==old)break;
     }
     I rad=fl(bl*gb.y.l+(X<0?Hhi:bl)*X-gb.y.r*Y,db)-rb;
     for(auto u:tb)if(u.e)rad=max(rad,u.e+fl((X<0?u.hx:u.lx)*X-u.hy*Y,S));
     if(pair(b.e,rad))return true;
   }
   return false;
 };
 if(movable(A,B,CA,CB,P,w,r,nu,nv,k,dA,dB,ra,rb)||movable(B,A,CB,CA,T,r,w,nv,nu,negR(k),dB,dA,rb,ra))return true;
 if(tryArc(A.e,B.r,r,nv,negR(k),CA.y.l,radius(CB,rb,dB,T))&&nearEnd(A,CA,ra,dA,P,w,nu,k))return true;
 if(tryArc(B.e,A.r,w,nu,k,CB.y.l,radius(CA,ra,dA,P))&&nearEnd(B,CB,rb,dB,T,r,nv,negR(k)))return true;
 return false;
}
struct Box{Range h,x,u,k;};
atomic<bool>stop(false);
thread_local long long countt=0;
thread_local int deepest=0;
thread_local long long splitBoxes=0;
thread_local long long internal=0,emptyBoxes=0,easyBoxes=0,fanBoxes=0;
// The function returns true only for an infeasible box or a certified box.
// clip() removes points using necessary conditions only. On failure we
// subdivide the remaining closed box along a longest weighted dimension.
bool cert(Box &in,int dep){
  auto &[h,x,u,k]=in;
  Range v={L-h.r-u.r,L-h.l-u.l},y;
  I al=0,ar=0,bl=0,br=0;
  for(int it=0;it<4;it++){
    al=root(Q+sq(h.l));ar=up(Q+sq(h.r));
    if(!x.clip(al-M,ar/2+1))return ++emptyBoxes,true;
    y={max(al-x.r,al/2),ar-x.l};
    bl=root(Q+sq(max({0LL,k.l,-k.r})));
    br=up(Q+sq(max(k.r,-k.l)));
    if(!u.clip(max({minspan(x.l,bl),x.l-k.r,L-h.r-v.r}),min(L-root(bl*bl+sq(x.l)),L-h.l-v.l)))return ++emptyBoxes,true;
    if(!v.clip(max({minspan(y.l,bl),y.l+k.l,L-h.r-u.r}),min(L-root(bl*bl+sq(y.l)),L-h.l-u.l)))return ++emptyBoxes,true;
    if(!h.clip(L-u.r-v.r,L-u.l-v.l))return ++emptyBoxes,true;
    I z=min({u.r*u.r-x.l*x.l,v.r*v.r-y.l*y.l,sq(L-u.l)-Q-x.l*x.l,sq(L-v.l)-Q-y.l*y.l});
    if(z<0)return ++emptyBoxes,true;
    if(!k.clip(max(-up(z),x.l-u.r),min(up(z),v.r-y.l)))return ++emptyBoxes,true;
    if(!x.clip(max({al-v.r,al+k.l-v.r,al-up(sq(L-v.l)-bl*bl),al-up(Q+sq(v.r)-bl*bl)}),min({u.r+k.r,up(sq(L-u.l)-bl*bl),up(Q+sq(u.r)-bl*bl)})))return ++emptyBoxes,true;
  }
  // refresh final bounds
  al=root(Q+sq(h.l));ar=up(Q+sq(h.r));y={max(al-x.r,al/2),ar-x.l};
  bl=root(Q+sq(max({0LL,k.l,-k.r})));br=up(Q+sq(max(k.r,-k.l)));
  Dual CA,CB;CA.init(y,v,al,ar,bl,br);CB.init(x,u,al,ar,bl,br);
  if(CA.hi<0||CB.hi<0)return ++emptyBoxes,true;
  I w=u.r+k.r,r=v.r-k.l;
  if(w<x.l||r<y.l)return ++emptyBoxes,true;
  I na=Q+sq(h.r),nu=Q+sq(u.r),nv=Q+sq(v.r);
  I md=sq(L-h.l),ma=sq(L-v.l),mb=sq(L-u.l);
  I ja=al*bl/CA.dhi-cd(up(nv-sq(CA.dlo)),2);
  I jb=al*bl/CB.dhi-cd(up(nu-sq(CB.dlo)),2);
  // One relaxed face only. In pass() relax D, B or A respectively.
  // On that face only, support at its own vertex may ignore its outer arc.
  auto pass=[&](Rads a,Rads b,I d){
    I e=max(a.e,b.e);

    bool ta=tri(a.r,b.r,d,na,nu,ma),tb=tri(a.r,b.r,d,na,mb,nv);
    auto td=[&](I t){return tri(a.r,b.r,t,md,nu,nv)||
          (tri(a.r,t,e,nu,sq(w),sq(br))&&tri(b.r,t,e,nv,sq(r),sq(br)));};
    return (ta&&tb&&td(bl)) || (td(d)&&
       ((ta&&tri(a.r,jb,d,na,mb,nv))||(tb&&tri(ja,b.r,d,na,nu,ma))));
  };
  Rads A=CA.calc(0),B=CB.calc(0);
  Cap P,T;P.init(x,w,h.l,al,ar,k.r,bl,CA.hi);T.init(y,r,h.l,al,ar,-k.l,bl,CB.hi);
  P.wlo=max(x.l,u.l+k.l);T.wlo=max(y.l,v.l-k.r);
  P.m=L-v.l;P.ml=L-v.r;P.hr=h.r;T.m=L-u.l;T.ml=L-u.r;T.hr=h.r;
  I d=bl-max(P.lim,T.lim);
  if(pass(A,B,d))return ++easyBoxes,true;
  // qA bounds J_A using the reflected formula. qB bounds J_B.
  I qA=diag(y,v,L-u.l,al,ar,bl,br,CB.hi);
  I qB=diag(x,u,L-v.l,al,ar,bl,br,CA.hi);
  auto adjust=[](Rads val, Dual g,I cap,I Hhi){
    I old=cd(up(g.dwell-sq(g.dlo)),2);
    I gain=pos(old-max(cap,cd(up(g.hi),2)));
    // g.E is clamped to zero so recalculate lower bound
    val.r=max(val.r,g.al*g.bl/g.dhi-old+gain);
    val.e=max(val.e,g.bl*g.y.l/up(sq(Hhi)+sq(g.y.r))-old+gain);
    for(I t:{50000,100000,150000,200000,250000,300000}){
       Rads r=g.calc(t);val.e=max(val.e,r.e);val.r=max(val.r,r.r);
    }
    return val;
  };
  I Hhi=min(up(min(nu,mb)-sq(x.l)),up(min(nv,ma)-sq(y.l)));
  if(Hhi<bl)return ++emptyBoxes,true;
  // Save the original squared deficits. After this point Dual.hi may
  // also store four times a certified squared upper bound on the
  // corresponding outer-arc height. Cap.sl always keeps the original.
  Dual UA=CA,UB=CB;
  if(max({h.len(),x.len(),u.len(),k.len()/3})<30000){
     int bins=max({h.len(),x.len(),u.len(),k.len()/3})<500?48:(max({h.len(),x.len(),u.len(),k.len()/3})<3000?16:6);
     I ca=ridge(CA,x,h,v,k.l,w,max(x.l,u.l+k.l),Hhi,qA,bins);
     I cb=ridge(CB,y,h,u,-k.r,r,max(y.l,v.l-k.r),Hhi,qB,bins);
     CA.hi=min(CA.hi,sq(2*ca));CB.hi=min(CB.hi,sq(2*cb));
  }
  A=adjust(A,CA,qA,Hhi);B=adjust(B,CB,qB,Hhi);
  if(pass(A,B,d))return ++easyBoxes,true;
  P.compute();T.compute();
  d=bl-max(P.lohi[0],T.lohi[0]);
  if(pass(A,B,d))return ++easyBoxes,true;
  if(max({h.len(),x.len(),u.len(),k.len()/3})>35000)return false;
  // The last abscissa bin extends to X=1. This test keeps all bins covered.
  if(w+x.r>2*S||r+y.r>2*S)return false;
  for(int i=1;i<=65;i++){
    P.lohi[i]=P.bound((i-16)*S/50,P.lohi[i-1]);
    T.lohi[i]=T.bound((i-16)*S/50,T.lohi[i-1]);
  }
  P.cache();T.cache();
  for(I t=20000;t<=500000;t+=20000){
    I norm=up(Q+t*t);
    for(I f:{t,-t})d=max(d,fl((bl-max(P.sup(f),T.sup(-f)))*S,norm));
  }
  if(pass(A,B,d))return ++easyBoxes,true;
  // Extended tests. high=true means that D has been relaxed.
  // Both sep calls are disabled there, since their boundary argument
  // requires the original nonpositive D height all along the bottom.
  auto all=[&](Rads A,Rads B,I d,Dual CA,Dual CB){
    auto complete=[&](I d0,I top0,bool high){
      bool goodA=!high&&sep(CA,qA,top0,Hhi,x,u,w,bl,br,P,T);
      bool goodB=!high&&sep(CB,qB,top0,Hhi,y,v,r,bl,br,T,P);
      I e=max(A.e,B.e);
      bool ok=((goodA&&goodB)||tri(A.r,B.r,d0,md,nu,nv)||
          (tri(A.r,d0,e,nu,sq(w),sq(br))&&tri(B.r,d0,e,nv,sq(r),sq(br)))||
          (goodA&&tri(B.r,d0,A.e,nv,sq(r),sq(br)))||
          (goodB&&tri(A.r,d0,B.e,nu,sq(w),sq(br))));
      if(ok||dep<10)return ok;
      if(high&&flex(CA,CB,qA,qB,Hhi,max(P.lohi[0],T.lohi[0]),bl,br,A,B,w,r,nu,nv,k,P,T))return true;
      auto a=A,b=B;
      I d=d0;
      I lo=0,hi=400000;
      while(hi-lo>100){I c=(lo+hi)/2;
        if(tri(a.r-c,b.r-c,d-c,na,min(mb,nu),min(ma,nv)))lo=c;
        else hi=c;
      }
      if(b.e>0 && (goodB || tri(b.r,d,b.e,nv,sq(r),sq(br)))){
        Disk pa[]={ {negR(u),0,a.r},{k,0,b.e},{{0,0},S,d} };
        I ss[]={sq(w),sq(br),nu};
        if(fan(pa,3,ss,lo))return true;
      }
      if(a.e>0 && (goodA || tri(a.r,d,a.e,nu,sq(w),sq(br)))){
        Disk pb[]={ {negR(v),0,b.r},{negR(k),0,a.e},{{0,0},S,d} };
        I ss[]={sq(r),sq(br),nv};
        if(fan(pb,3,ss,lo))return true;
      }
      Disk p[]={ {negR(u),0,a.r},{k,0,e},{v,0,b.r},{{0,0},S,d} }; I sides[]={sq(w),sq(r),nv,nu};
      if(e>0&&fan(p,4,sides,lo))return true;
      Disk p3[]={ {negR(u),0,a.r},{v,0,b.r},{{0,0},S,d} }; I s3[]={md,nv,nu};
      if(fan(p3,3,s3,lo))return true;

      return false;
    };
    I savedFloor=-1;
    auto face=[&](I a,I b,bool left){
      if(left?tri(a,b,d,na,nu,ma):tri(a,b,d,na,mb,nv))return true;
      if(dep<10)return false;
      I lo=0,hi=400000;
      while(hi-lo>100){I c=(lo+hi)/2;
        if(tri(a-c,b-c,d-c,na,min(mb,nu),min(ma,nv)))lo=c;
        else hi=c;
      }
      I dda=up(sq(Hhi)+sq(CA.y.r)),ddb=up(sq(Hhi)+sq(CB.y.r));
      I slopeFloor=fl(al*(bl-max(P.lohi[0],T.lohi[0]))-dda*max(qA,cd(up(CA.hi),2))-ddb*max(qB,cd(up(CB.hi),2)),ar+dda+ddb);
      if(savedFloor<0 && ( (left&&a+d>root(nu)&&b+d>L-v.l) || (!left&&b+d>root(nv)&&a+d>L-u.l) ) ){
        savedFloor=pos(slopeFloor);
        I rA=max(qA,cd(up(CA.hi),2)),rB=max(qB,cd(up(CB.hi),2));
        for(I t=40000;t<=500000;t+=40000){
          auto test=[&](Cap&U,Cap&V,I da,I db,I qa,I qb){
             I cap=max(min(U.sup(t),U.limited(t,U.lohi[0])),min(V.sup(-t),V.lohi[0]+cd(t*(V.w+V.x.r),2*S)));
             I ca=S+cd(t*U.x.r,bl),cb=S-t*V.x.l/Hhi;
             I num=al*(bl-cap)-cd(ca*da,S)*qa-cd(cb*db,S)*qb;
             I den=cd(ca*da+cb*db+ar*up(Q+sq(t)),S);
             savedFloor=max(savedFloor,fl(num,den));
          };
          if(P.lohi[0]>T.lohi[0])test(P,T,dda,ddb,rA,rB);
          else test(T,P,ddb,dda,rB,rA);
        }
      }
      lo=max(lo,savedFloor-1);
      if(left){
         Disk p[]={ {negR(h),0,b},{u,0,d},{{0,0},S,a} };I sides[]={ma,nu,na};
         return fan(p,3,sides,lo);
      }
      Disk p[]={ {negR(h),0,a},{v,0,d},{{0,0},S,b} };I sides[]={mb,nv,na};
      return fan(p,3,sides,lo);
    };
    bool ta=face(A.r,B.r,true);
    if(!ta&&ja<=A.r)return false;
    bool tb=face(A.r,B.r,false);
    if(ta&&tb&&complete(bl,0,true)) return true;
    if(((ta&&face(A.r,max(B.r,jb),false))||(tb&&face(max(A.r,ja),B.r,true)))&&
      complete(d,max(P.lohi[0],T.lohi[0]),false))return true;
    return false;
  };
  if(all(A,B,d,CA,CB))return ++fanBoxes,true;
  I size=max({h.len(),x.len(),u.len(),k.len()/3});
  if(size>14000||dep<10)return false;
  if(min(UA.hi,UB.hi)<Q/3 && size<12000 && h.l<440000){
    int n=size>6500?24:(size>2000?48:(size>700?72:120));
    qB=combo(UA,x,u,w,Hhi,qB,n);
    qA=combo(UB,y,v,r,Hhi,qA,n);
    A=adjust(A,CA,qA,Hhi);B=adjust(B,CB,qB,Hhi);
    if(all(A,B,d,CA,CB))return ++fanBoxes,true;
  }
  // Split by the actual peak on AE (or BE in the reflected call).
  // A successful all() is recorded for each branch. No assumption
  // about monotonicity of the boolean tests is required.
  auto condition=[&](bool left,I qA0,I qB0,Rads A0,Rads B0){
    qA=qA0;qB=qB0;A=A0;B=B0;
    I peak=left?P.lohi[0]:T.lohi[0],opp=left?T.lohi[0]:P.lohi[0];
    if(!peak)return false;
    Cap &X=left?P:T,&Y=left?T:P;
    auto tilted=[&](I z){
      I radius=max(d,bl-max(z,opp));
      for(I t=size<500?20000:40000;t<=500000;t+=(size<500?20000:40000)){
        I best=max(X.limited(t,z),Y.sup(-t));
        radius=max(radius,fl((bl-best)*S,up(Q+sq(t))));
        best=max(Y.sup(t),min(X.sup(-t),z+cd(t*(X.w+X.x.r),2*S)));
        radius=max(radius,fl((bl-best)*S,up(Q+sq(t))));
      }
      return radius;
    };
    auto lowTest=[&](I z){
      X.lohi[0]=z;
      bool ok=all(A,B,tilted(z),CA,CB);
      X.zmin=0;X.lohi[0]=peak;
      return ok;
    };
    I lo=0,hi=peak;
    if(!lowTest(lo))return false;
    if(h.l<365000&&size>=1000&&left==false)return false;
    while(hi-lo>(size<500?300:1500)){
      I z=(lo+hi)/2;
      if(lowTest(z))lo=z;else hi=z;
    }
    int bins=size>6500?16:(size>2500?32:(size>500?48:96));
    auto verifySlab=[&](I lo,I upPeak){
      I rad=tilted(upPeak);
      if(left){
        qB=highDiag(P,UA,x,u,h,v,k.r,w,Hhi,lo,qB,bins);
        B=adjust(B,CB,qB,Hhi);
      }else{
        qA=highDiag(T,UB,y,v,h,u,-k.l,r,Hhi,lo,qA,bins);
        A=adjust(A,CA,qA,Hhi);
      }
      if(all(A,B,rad,CA,CB))return true;
      I cap=left?qA:qB;
      auto better=[&](I target){
        Dual ga=CA,gb=CB;
        if(left)ga.hi=sq(2*target);else gb.hi=sq(2*target);
        Rads aa=left?adjust(A,ga,qA,Hhi):A,bb=left?B:adjust(B,gb,qB,Hhi);
        return all(aa,bb,rad,ga,gb);
      };
      if(!better(cap))return false;
      I bottom=cap,top=cd(up(left?CA.hi:CB.hi),2);
      while(top-bottom>(size<500?120:800)){
        I z=(bottom+top)/2;
        if(better(z))bottom=z;else top=z;
      }
      return left?highArc(UA,x,h,v,k.l,w,max(x.l,u.l+k.l),Hhi,lo,bottom,bins):
          highArc(UB,y,h,u,-k.r,r,max(y.l,v.l-k.r),Hhi,lo,bottom,bins);
    };
    auto slab=[&](I floor,I ceiling){
      X.setPeak(floor); X.lohi[0]=ceiling;
      bool ok=verifySlab(floor,ceiling);
      X.zmin=0;X.lohi[0]=peak;
      return ok;
    };
    if(slab(lo,peak))return true;
    if(size>7100)return false;
    for(int count=0;count<(size<500?20:7);count++){
      I z=(2*lo+peak)/3;
      while(z>lo+(size<500?180:1200)&&!slab(lo,z))z=(lo+z)/2;
      if(z<=lo+(size<500?180:1200))return false;
      lo=z;
      if(slab(lo,peak))return true;
    }
    return false;
  };
  I qoA=qA,qoB=qB;Rads ao=A,bo=B;
  if(condition(true,qoA,qoB,ao,bo)||condition(false,qoA,qoB,ao,bo))return ++splitBoxes,true;
  // Both boundary peaks may be high. Bisect their Cartesian product.
  if(h.l<440000 && size<6200){
    qA=qoA;qB=qoB;A=ao;B=bo;
    I peakP=P.lohi[0],peakT=T.lohi[0];
    int bins=size>3500?32:size>1000?40:size>180?64:96;
    int budget=size>3500?55:size>1000?80:size>180?200:2400;
    struct Entry{I z,q;Rads r;};
    struct Entries{int n=0;Entry e[128];} ep,et;
    auto test=[&](I ul,I uh,I vl,I vh){
      auto at=[&](I floor,bool left,Entries &a)->Entry{
        for(int i=0;i<a.n;i++)if(a.e[i].z==floor)return a.e[i];
        I q=left?highDiag(P,UA,x,u,h,v,k.r,w,Hhi,floor,qoB,bins):
                 highDiag(T,UB,y,v,h,u,-k.l,r,Hhi,floor,qoA,bins);
        Entry entry{floor,q,left?adjust(bo,CB,q,Hhi):adjust(ao,CA,q,Hhi)};
        if(a.n<128)a.e[a.n++]=entry;
        return entry;
      };
      auto ea=at(vl,false,et),eb=at(ul,true,ep);
      qA=ea.q;qB=eb.q;A=ea.r;B=eb.r;
      P.setPeak(ul);T.setPeak(vl);P.lohi[0]=uh;T.lohi[0]=vh;
      I R=max(d,bl-max(uh,vh));
      I step=size>500?40000:20000;
      auto rad=[&](Cap& U,Cap& V,I a,I b){
        for(I t=step;t<=500000;t+=step){
          I norm=up(Q+sq(t));
          I c=min(V.sup(-t),b+cd(t*(V.w+V.x.r),2*S));
          if((bl-c)*S<=R*norm)continue;
          R=max(R,fl((bl-max(U.limited(t,a),c))*S,norm));
        }
      };
      if(uh>vh)rad(P,T,uh,vh);
      if(uh<vh)rad(T,P,vh,uh);
      bool ok=all(A,B,R,CA,CB);
      P.zmin=T.zmin=0;P.lohi[0]=peakP;T.lohi[0]=peakT;
      return ok;
    };
    auto cover=[&](auto&self,I a,I b,I c,I d)->bool{
      if(--budget<0)return false;
      if(test(a,b,c,d))return true;
      if(max(b-a,d-c)<180)return false;
      I m=(a+b)/2,n=(c+d)/2;
      if(b-a>=d-c)return self(self,m,b,c,d)&&self(self,a,m,c,d);
      return self(self,a,b,n,d)&&self(self,a,b,c,n);
    };
    if(cover(cover,0,peakP,0,peakT))return ++splitBoxes,true;
  }

  return false;
}
void dfs(Box b,int dep){
  if(stop)return;
  if((++countt)%50000==0)fprintf(stderr,"progress h=%lld visited %lld\n",b.h.l,countt);
  deepest=max(deepest,dep);
  if(cert(b,dep))return;
  Range* rs[4]={&b.h,&b.x,&b.u,&b.k};
  int j=0; I sz=0;
  for(int i=0;i<4;i++){
    I z=rs[i]->len()*(i==3?2:5);
    if(z>sz){j=i;sz=z;}
  }
  if(dep>=70||sz<15){
    if(!stop.exchange(true)){
      printf("unresolved at %d, box ",dep);
      for(auto r:rs)printf("[%lld,%lld] ",r->l,r->r);
      puts("");
    }
    return;
  }
  ++internal;
  Range &x=*rs[j]; I k=(x.l+x.r)/2;I z=x.r;
  if(x.l<0&&x.r>0&&dep<4)k=0;
  x.r=k;
    dfs(b,dep+1);
  x.l=k;x.r=z;dfs(b,dep+1);
}

int main(int argc,char **argv){
  M=cd(L*L-Q,2*L); D=cd(L*L+Q,2*L);
  I mn=(5*Q-L*L)/(2*L);
  const int N=128;
  int low=argc>1?atoi(argv[1]):0;
  int high=argc>2?atoi(argv[2]):N;
  if(low<0||high>N||low>=high)return 2;
  struct Stats{I total,it,ex,di,fa,sp;int dep;};
  vector<Stats> out(N);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic,1)
  #endif
  for(int j=0;j<high-low;j++){
    int i=low+(j*37)%(high-low);
    if((high-low)%37==0)i=j+low;
    if(low==0&&high==N){
      // Process the expensive roots first. This permutation is checked
      // independently by the per-root counts at the end of the run.
      if(j<16)i=14+j;
      else if(j<30)i=j-16;
      else i=j;
    }
    if(stop)continue;
    Box b={{mn+(M-mn)*i/N,mn+(M-mn)*(i+1)/N},{S-M,D/2+2},{0,L},{-M,M}};
    countt=internal=emptyBoxes=easyBoxes=fanBoxes=splitBoxes=deepest=0;
    dfs(b,0);
    if(stop)continue;
    out[i]={countt,internal,emptyBoxes,easyBoxes,fanBoxes,splitBoxes,deepest};
    if(countt!=internal*2+1||internal+1!=emptyBoxes+easyBoxes+fanBoxes+splitBoxes)abort();
    fprintf(stderr,"Root %d done, total %lld, depth %d (%lld %lld %lld %lld)\n",i,countt,deepest,emptyBoxes,easyBoxes,fanBoxes,splitBoxes);
  }
  if(stop)return 1;
  printf("L=%lld/%lld, h >= %lld/%lld, M <= %lld/%lld\n",L,S,mn,S,M,S);
  Stats g={};
  for(int i=low;i<high;i++){
    Stats t=out[i];
    I leaves=t.ex+t.di+t.fa+t.sp;
    if(leaves!=t.it+1 || t.total!=t.it+leaves)return 2;
    printf("root %3d, internal %lld, infeasible %lld, direct %lld, extended %lld, peak split %lld, depth %d\n",i,t.it,t.ex,t.di,t.fa,t.sp,t.dep);
    g.it+=t.it;g.total+=t.total;g.ex+=t.ex;g.di+=t.di;g.fa+=t.fa;g.sp+=t.sp;
    g.dep=max(g.dep,t.dep);
  }
  printf("roots [%d,%d), internal %lld, leaves %lld, total %lld, depth %d\n",low,high,g.it,g.total-g.it,g.total,g.dep);
  printf("infeasible %lld, direct %lld, extended %lld, peak split %lld\n",g.ex,g.di,g.fa,g.sp);
  puts(low==0&&high==N?"PASS: all parameter boxes accounted for.":"PASS: requested subrange only.");
  return 0;
}
