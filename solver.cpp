// CFD Studio Cloud 0.7.0. Steady 3D incompressible potential flow.
// Cell-centred finite volume, uniform imposed flux at inlet and outlet,
// zero flux on walls and solid faces. All input positions in wind frame, m.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>
#include <stdexcept>
using namespace std;
using V=array<double,3>;
V operator+(V a,V b){for(int i=0;i<3;i++)a[i]+=b[i];return a;}
V operator-(V a,V b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
V operator*(V a,double s){for(double& v:a)v*=s;return a;}
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double norm(V v){return sqrt(dot(v,v));}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
void check(bool good,const char* m){if(!good)throw runtime_error(m);}
using Tri=array<V,3>;
struct Field{
 int nx,ny,nz,s,n;
 array<int,3> d;
 V base;
 vector<unsigned char> fluid;
 vector<V> vel;
 double residual=0,balance=0,peak=0;
 int iterations=0,solid=0;
 Field(int r):nx(4*r),ny(3*r),nz(3*r),s((nx+2)*(ny+2)),n(s*(nz+2)),d{1,nx+2,s},base{.5*nx+.5,.5*ny+.5,.5*nz+.5},fluid(n),vel(n){
  for(int z=1;z<=nz;z++)for(int y=1;y<=ny;y++)for(int x=1;x<=nx;x++)fluid[idx(x,y,z)]=1;
 }
 int idx(int x,int y,int z)const{return x+y*d[1]+z*s;}
 // Separating axes for triangle vs axis-aligned voxel. This conservative
 // wall treatment can thicken a thin sheet by one cell on either side.
 uint64_t budget=0;
 void mark(const Tri& t){
  int lo[3],hi[3];for(int j=0;j<3;j++){
   lo[j]=int(ceil(min({t[0][j],t[1][j],t[2][j]})-.5000001));
   hi[j]=int(floor(max({t[0][j],t[1][j],t[2][j]})+.5000001));
  }
  budget+=uint64_t(hi[0]-lo[0]+1)*(hi[1]-lo[1]+1)*(hi[2]-lo[2]+1);
  check(budget<=38000000,"模型有大量交疊面，請簡化幾何後再試。");
  V ax[10];int count=0;
  V normal=cross(t[1]-t[0],t[2]-t[0]);if(dot(normal,normal)<1e-26)return;
  ax[count++]=normal;
  for(int a=0;a<3;a++)for(int j=0;j<3;j++){V e{};e[j]=1;ax[count++]=cross(t[(a+1)%3]-t[a],e);}
  double l[10],h[10];
  for(int k=0;k<count;k++){
   V a=ax[k];double u=dot(t[0],a),v=dot(t[1],a),w=dot(t[2],a),pad=.5000001*(abs(a[0])+abs(a[1])+abs(a[2]));
   l[k]=min({u,v,w})-pad;h[k]=max({u,v,w})+pad;
  }
  for(int z=lo[2];z<=hi[2];z++)for(int y=lo[1];y<=hi[1];y++)for(int x=lo[0];x<=hi[0];x++){
   int j=idx(x,y,z); if(!fluid[j])continue;
   bool hit=true;for(int k=0;k<count;k++){double v=x*ax[k][0]+y*ax[k][1]+z*ax[k][2];if(v<l[k]||v>h[k]){hit=false;break;}}
   if(hit)fluid[j]=0;
  }
 }
 void seal(){
  vector<int> q{idx(1,1,1)};fluid[q.front()]=2;
  for(size_t i=0;i<q.size();i++){int p=q[i];for(int off:d)for(int t:{p-off,p+off})if(fluid[t]==1){fluid[t]=2;q.push_back(t);}}
  for(auto &b:fluid)b=b==2;
  solid=nx*ny*nz-int(q.size());
  check(solid>=6,"網格辨識不到有效表面，請檢查尺寸、重疊面與破洞。");
 }
 // A = -discrete Laplacian on the connected exterior. The right hand
 // side sums to zero. Only potential differences have physical meaning.
 void solve(){
  vector<double> phi(n),r(n),p(n),ap(n);
  vector<int> id;id.reserve(n);
  vector<int> correction;
  double rr=0;
  for(int z=1;z<=nz;z++)for(int y=1;y<=ny;y++)for(int x=1;x<=nx;x++){
   int j=idx(x,y,z);if(!fluid[j])continue;id.push_back(j);
   double b=double(x==nx||fluid[j+1])-double(x==1||fluid[j-1]);
   p[j]=r[j]=b;rr+=b*b;
   int m=6;for(int a:d)m-=fluid[j-a]+fluid[j+a];if(m)correction.push_back(j*8+m);
  }
  const double ref=rr;check(ref>0,"無有效迎風面。");
  for(int it=1;it<=800;it++){
   for(int j:id)ap[j]=6*p[j]-p[j+1]-p[j-1]-p[j+d[1]]-p[j-d[1]]-p[j+s]-p[j-s];
   for(int m:correction)ap[m>>3]-=(m&7)*p[m>>3];
   double pap=0;for(int j:id)pap+=p[j]*ap[j];check(pap>0,"線性系統不穩定。");
   double alpha=rr/pap,rr2=0;
   for(int j:id){phi[j]+=alpha*p[j];r[j]-=alpha*ap[j];rr2+=r[j]*r[j];}
   iterations=it;residual=sqrt(rr2/ref);if(residual<1e-6)break;
   double beta=rr2/rr;rr=rr2;for(int j:id)p[j]=r[j]+beta*p[j];
  }
  check(residual<1e-6,"速度勢未收斂，請降低網格或檢查幾何。");
  for(int j:id){
   double div=0;int x=j%d[1];
   for(int a=0;a<3;a++){
    int k=d[a];double u=(a==0);
    double in=fluid[j-k]?u+phi[j]-phi[j-k]:double(a==0&&x==1);
    double out=fluid[j+k]?u+phi[j+k]-phi[j]:double(a==0&&x==nx);
    vel[j][a]=.5*(out+in);div+=out-in;
   }
   balance=max(balance,abs(div));peak=max(peak,norm(vel[j]));
  }
  check(isfinite(peak)&&balance<1e-4,"流量守恆未達設定容差。");
 }
 bool open(V p)const{
  if(p[0]<.5||p[1]<.5||p[2]<.5||p[0]>=nx+.5||p[1]>=ny+.5||p[2]>=nz+.5)return false;
  return fluid[idx(int(p[0]+.5),int(p[1]+.5),int(p[2]+.5))];
 }
 V sample(V p)const{
  if(!open(p))return {};
  int x=int(p[0]),y=int(p[1]),z=int(p[2]);V v{};double w=0;
  for(int k=z;k<=z+1;k++)for(int j=y;j<=y+1;j++)for(int i=x;i<=x+1;i++){
   int a=idx(i,j,k);if(!fluid[a])continue;
   double q=(1-abs(p[0]-i))*(1-abs(p[1]-j))*(1-abs(p[2]-k));v=v+vel[a]*q;w+=q;
  }return w>0?v*(1/w):V{};
 }
 // DDA traversal tests every voxel crossed by a segment, including
 // near-corner crossings. Never join two portions through a solid.
 bool clear(V p,V q)const{
  if(!open(p)||!open(q))return false;
  V a=q-p;int pos[3],inc[3];double next[3],dt[3];
  for(int j=0;j<3;j++){
   pos[j]=int(p[j]+.5);inc[j]=a[j]>0?1:-1;
   next[j]=abs(a[j])<1e-12?2:(pos[j]+.5*inc[j]-p[j])/a[j];
   dt[j]=abs(a[j])<1e-12?2:abs(1/a[j]);
  }
  for(int k=0;k<9;k++){
   int j=min_element(next,next+3)-next;if(next[j]>=1)return true;
   pos[j]+=inc[j];next[j]+=dt[j];if(!fluid[idx(pos[0],pos[1],pos[2])])return false;
  }return false;
 }
};
double fract(double f){return f-floor(f);}
struct Point{float x,y,z,t,phase,ratio;};
int main(){
 try{
  float a[8];cin.read((char*)a,sizeof a);check(cin&&a[0]==7001,"不相容的輸入。");
  for(float v:a)check(isfinite(v),"無效的設定值。");
  check(a[1]>=1&&a[1]<=600000&&a[1]==floor(a[1])&&(a[2]==16||a[2]==22||a[2]==28),"面數或網格超出範圍。");
  int faces=int(a[1]),N=int(a[2]);double U=a[3],rho=a[4],margin=a[5];
  check(U>0&&U<=100&&rho>0&&rho<=3000&&margin>=0&&margin<=.4,"請確認流速、介質及入口範圍。");
  vector<float> data(faces*9);cin.read((char*)data.data(),data.size()*sizeof(float));check(bool(cin),"模型不完整。");
  V lo{1e8,1e8,1e8},hi=lo*(-1);
  for(int i=0;i<faces*9;i++){int k=i%3;double x=data[i];check(isfinite(x)&&abs(x)<1e5,"模型座標無效。");lo[k]=min(lo[k],x);hi[k]=max(hi[k],x);}
  V width=hi-lo,center=(lo+hi)*.5;
  const double L=*max_element(width.begin(),width.end()),h=L/N;
  check(L>1e-5&&L<1e4,"尺寸無效。");Field F(N);
  for(int i=0;i<faces;i++){
   Tri t;for(int j=0;j<3;j++)for(int k=0;k<3;k++)t[j][k]=(data[9*i+3*j+k]-center[k])/h+F.base[k];
   F.mark(t);
  }
  F.seal();F.solve();
  vector<Point> points;vector<int> sizes;
  const double ry=max(width[1]/h*(.5+margin),1.7),rz=max(width[2]/h*(.5+margin),1.7);
  const double start=F.base[0]-.5*width[0]/h-.83*N,end=F.base[0]+.5*width[0]/h+1.18*N;
  for(int i=0;i<1000&&sizes.size()<120;i++){
   V p{start,F.base[1]+ry*(2*fract(.5+i*.754877666)-1),F.base[2]+rz*(2*fract(.5+i*.569840296)-1)};
   size_t old=points.size();double travel=0,phase=fract(.23+i*.41421356237);
   for(int k=0;k<9*N;k++){
    V v=F.sample(p);double speed=norm(v);if(speed<.025)break;
    V w=(p-F.base)*h+center;points.push_back({float(w[0]),float(w[1]),float(w[2]),float(travel),float(phase),float(speed)});
    if(p[0]>=end)break;
    double dt=min(.54,max(.01,end-p[0]))/speed;
    V mid=p+v*(.5*dt);if(!F.clear(p,mid))break;
    V b=F.sample(mid);if(norm(b)<.02)break;
    dt=min(dt,.63/norm(b));V q=p+b*dt;if(!F.clear(p,q))break;
    p=q;travel+=dt*h;
   }
   if(points.size()>old+4&&points.back().x>=center[0]+(end-F.base[0]-.01)*h)sizes.push_back(int(points.size()-old));
   else points.resize(old);
  }
  check(sizes.size()>=4,"完整流線不足，請增加入口留白或加密網格。");
  static_assert(sizeof(Point)==24&&sizeof(int)==4);
  float hdr[]={7002,float(sizes.size()),float(points.size()),float(F.nx),float(F.ny),float(F.nz),float(F.solid),float(h),float(F.residual),float(F.balance),float(F.iterations),float(F.peak*U),float(L),float(U),float(.5*rho*U*U),float(*min_element(width.begin(),width.end())/h)};
  cout.write((char*)hdr,sizeof hdr);cout.write((char*)sizes.data(),sizes.size()*4);cout.write((char*)points.data(),points.size()*sizeof(Point));
 }catch(exception& e){cerr<<e.what();return 2;}
}
