#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using D=vector<double>;using S=string;
constexpr double pi=M_PI;
struct Run{
 int pc,a,b,rep;bool small;
 mt19937_64 rng;normal_distribution<double>normal;
 Run(int n,int c,int r,bool test):pc(n),a(c%4),b(c/4),rep(r),small(test),rng(1000003ULL*n+r){}
 double U(){return generate_canonical<double,53>(rng);}
 double G(){return normal(rng);}
};
struct Record{
 ostringstream o;
 Record(){o<<setprecision(9);}
 void val(S k,double x){if(!isfinite(x))throw runtime_error("numeric");o<<",\""<<k<<"\":"<<x;}
 void vec(S k,const D&v){o<<",\""<<k<<"\":[";int j=0;for(auto x:v){if(!isfinite(x))throw runtime_error("nonfinite");o<<(j++?",":"")<<x;}o<<"]";}
};
void execute(Run&,Record&);
int main(int argc,char**argv){
 if(argc<5)return 2;
 int pc=stoi(argv[1]),task=stoi(argv[2]);bool quick=argc>5;
 double deadline=omp_get_wtime()+stod(argv[3]);int cnt=quick?8:atoi(getenv("RUNS"));
 vector<S>rows(cnt);int fail=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:fail)
 for(int i=0;i<cnt;i++){
    if(omp_get_wtime()>deadline)continue;
    int c=quick?i:task*2+i%2,rep=quick?0:i/2;
    try{Run r(pc,c,rep,quick);Record row;execute(r,row);
        rows[i]="{\"case\":"+to_string(c)+",\"rep\":"+to_string(rep)+row.o.str()+"}";}
    catch(exception&e){fail++;}
 }
 ofstream f(argv[4]);f<<"{\"problem\":\"PC-"<<pc<<"\",\"task\":"<<task<<",\"requested\":"<<cnt<<",\"failed\":"<<fail<<",\"cases\":[";
 int k=0;for(auto&s:rows)if(s.size())f<<(k++?",":"")<<s<<"\n";
 f<<"]}\n";f.close();return !k||!f;
}
void rotation(Run&r,Record&o){
 bool pop=r.pc==8587;int N=32,n=r.small?500:5000;
 double mass=pop?(10+6*r.a+6*r.U()):18,Z=pop?pow(10.,2*r.U()-2):.3;
 double spin=pop?exp(.6*r.G()):1,B=.01*exp(r.G()),dt=1./n;
 double mixing=pop?.04:.01*(1+3*(r.a%2)),mag=pop?.4:.08*(1+8*(r.a/2)),start=(!pop&&r.b)?.4:0;
 D J(N),F(N),G(N),I(N),W(N),P(N),T(N),flux(N+1);double old=0,wind=0;
 for(int i=0;i<N;i++){double x=(i+.5)/N;
  J[i]=spin*(1+.25*x);F[i]=B*(.3+r.G());G[i]=B*r.G();old+=J[i];}
 for(int t=0;t<=n;t++){
  double y=t*dt;for(int i=0;i<N;i++){
   double x=(i+.5)/N;
   I[i]=exp(-3*y*(1-.85*x*x)*pow(mass/18.,.18));
   W[i]=J[i]/I[i];P[i]=F[i]/I[i];T[i]=G[i]/I[i];
  }
  if(t==n)break;
  if(y<start)continue;
  for(int i=1;i<N;i++){
   double x=i/double(N),nu=mixing*(1+3*(y>.75&&x<.5));
   double omega=(W[i]-W[i-1])*N,stress=P[i]*T[i];
   flux[i]=(.5*(I[i]+I[i-1]))*(nu*omega+mag*tanh(stress));
   G[i]+=dt*(x*omega*F[i]-2*G[i]);F[i]+=sqrt(dt)*B*(1+y)*r.G();
  }
  double sink=J.back()*.5*pow(Z,.6)*dt*N;wind+=sink;
  J.back()-=sink;
  if(pop&&r.b&&t==n/2)J.back()+=4*spin;
  for(int i=0;i<N;i++)J[i]+=dt*N*(flux[i+1]-flux[i]);
 }
 o.val("mass",mass);o.val("metallicity",Z);o.val("initialSpin",spin);o.val("Jbudget",accumulate(J.begin(),J.end(),0.)-old+wind-(pop&&r.b?4*spin:0));o.vec("omega",W);o.vec("poloidal",P);o.vec("toroidal",T);
}
void sun(Run&r,Record&o){
 double tilt=.08+.1*r.a,err=r.b?.35:.05,p=1,q=.9,obs=1;
 double sx=0,sy=0,v=0,w=0,c=0,m=0,base=0,mean=0;
 int n=r.small?100:16000;
 for(int i=0;i<n+100;i++){
  double pred=.8*obs+.2*q;
  double next=abs((.8*p+.2*q)*(1+.15*r.G()));
  if(i>=100){sx+=pred;sy+=next;v+=pred*pred;w+=next*next;c+=pred*next;
   m+=pow(next-pred,2);base+=pow(next-q,2);}
  p=fabs(2*next/(1+next*next)*(1+tilt*r.G())+.08*r.G());
  obs=p+err*r.G();q=next;
 }
 o.val("skillCorr",(c-sx*sy/n)/sqrt((v-sx*sx/n)*(w-sy*sy/n)));
 o.val("rmse",sqrt(m/n));o.val("persistenceRmse",sqrt(base/n));o.val("meanPeak",sy/n);
}
using V=array<double,3>;
double dot(V a,V b){return inner_product(a.begin(),a.end(),b.begin(),0.);}
V add(V a,V b,double s=1){for(int j=0;j<3;j++)a[j]+=s*b[j];return a;}
V mul(V a,double s){return add({},a,s);}
V unit(V a){return mul(a,1./sqrt(dot(a,a)));}
V dip(V m,V x){return mul(add(mul(unit(x),3*dot(unit(x),m)),m,-1),pow(dot(x,x),-1.5));}
void psyche(Run&r,Record&o){
 double dx=r.b?.36:.12,R=111000,M=.1*pow(10.,2*r.U()),dur=20+180*r.U();V net{},axis={0,0,1};vector<V> pos,dm;
 if(r.a==3)axis=unit({r.G(),r.G(),r.G()});
 for(double x=-1+r.U()*dx;x<1;x+=dx)for(double y=-1+r.U()*dx;y<1;y+=dx)for(double z=-1+r.U()*dx;z<1;z+=dx){
  V u={x,y,z};double l=sqrt(dot(u,u));if(l>1||l<.5)continue;
  V d=unit({r.G(),r.G(),r.G()});double cooling=800*pow(1-l,2);
  if(r.a&&cooling<dur){
   V a=r.a==2?unit(dip(axis,u)):axis;d=unit(add(d,a,1.5));}
  V m=mul(d,M*pow(dx*R,3));dm.push_back(m);pos.push_back(u);net=add(net,m);
 }
 double residual=0,tot=0;
 for(int i=0;i<(r.small?16:256);i++){
  V x=mul(unit({r.G(),r.G(),r.G()}),1.5),b={};
  for(int j=0;j<pos.size();j++)b=add(b,dip(dm[j],add(x,pos[j],-1)));
  auto e=add(b,dip(net,x),-1);residual+=dot(e,e);tot+=dot(b,b);
 }
 o.val("durationMyr",dur);o.val("M_Apm",M);o.val("moment_Am2",sqrt(dot(net,net)));o.val("absCosTilt",abs(unit(net)[2]));o.val("nonDipoleFraction",residual/tot);
}
void lunar(Run&r,Record&o){
 int N=64,n=r.small?500:30000;double dt=.001,dx=1.6/N,center=1.35+.17*r.a,init=1+2*r.U(),cool=1+6*r.U();
 D l(N),v(N),u(N),w(N),S,A,E;double sum=0,moon=0,sats=0,earth=0;
 for(int i=0;i<N;i++)sum+=l[i]=exp(-.5*pow((1+(i+.5)*dx-center)/.18,2));
 for(int i=0;i<N;i++){v[i]=l[i]*init/sum*(r.b?.85:.2);l[i]=l[i]*init/sum-v[i];}
 for(int t=0;t<n;t++){
  for(int i=0;i<N;i++){
   double c=v[i]*dt/cool;v[i]-=c;l[i]+=c;
   if(1+(i+.5)*dx>sqrt(2.9)){double z=l[i]*dt*2;l[i]-=z;sats+=z;}
   w[i]=v[i]*dt*.004/(dx*dx);u[i]=l[i]*dt*(.0004+.01*l[i])/(dx*dx);
  }
  for(int i=0;i<N;i++){
   auto move=[&](D&m,D&f){m[i]+=(i?f[i-1]:0)+(i<N-1?f[i+1]:f[i])-2*f[i];};
   move(l,u);move(v,w);
  }
  earth+=u[0]+w[0];double capture=sats*dt*(.15+moon),fall=sats*dt*.07;
  sats-=capture+fall;moon+=capture;earth+=fall;
  if((t+1)%(n/10)==0){S.push_back(sats);A.push_back(moon);E.push_back(earth);}
 }
 o.val("initial",init);o.val("cooling",cool);o.val("eta",moon/init);o.vec("moon",A);o.vec("lost",E);o.vec("satellites",S);
 o.val("massError",moon+earth+sats+accumulate(l.begin(),l.end(),0.)+accumulate(v.begin(),v.end(),0.)-init);
}
void column(Run&r,Record&o){
 double rate=1+2*r.a,B=.2+2*r.U(),E=1,h=1,u=0,z=0,m=1,dt=.001;
 int n=r.small?2000:100000;D H,L,V;double sum=0,s=0;
 for(int t=0;t<n;t++){
  z+=-.01*z+sqrt(.0199)*r.G();
  double tau=m/h/(1+B*B)*(r.b?exp(.6*z-.18):1);
  double Lx=E/(.15+tau),settle=m/(.5+h);
  double p=E/(3*h);
  u+=dt*((p-.2*rate-.1*m)/m-2*u);u=max(u,(.05-h)/dt);h+=dt*u;
  E+=dt*(rate-Lx-p*u-.1*E*settle/m);m+=dt*(rate-settle);
  if(t>=n/2){sum+=Lx;s+=Lx*Lx;}
  if((t+1)%(n/100)==0){H.push_back(h);L.push_back(Lx);V.push_back(m/h);}
 }
 o.val("B",B);o.val("rate",rate);o.val("meanL",sum*2/n);o.val("fracRms",sqrt(max(0.,s*n*.5/(sum*sum)-1)));o.vec("height",H);o.vec("luminosity",L);o.vec("density",V);
}
void execute(Run&r,Record&o){
 switch(r.pc){case 6708:case 8587:rotation(r,o);break;case 768:sun(r,o);break;case 14759:psyche(r,o);break;case 11237:lunar(r,o);break;case 9027:column(r,o);break;default:throw runtime_error("unknown");}
}
