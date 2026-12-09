// Numerical pilot only. Exact rational residual certification is separate.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using Big=mpf_class;
template<class R> R powi(R x,int n){R z=1;while(n){if(n&1)z*=x;x*=x;n>>=1;}return z;}
constexpr int O=22,P=24, NM=19;
bool trigger_mode=false;
struct BI{int i,j;};
struct Term{int idx; long v;};
std::vector<BI> inds;
int ids[O+2][O+2];
std::vector<std::vector<Term>> corner;
long C[2*O+3][2*O+3];
long bn(int m,int r){if(m==0)return r==0;return (r%2?-1:1)*C[m+r-1][r];}
void setup(){
 for(int n=0;n<2*O+3;n++){C[n][0]=C[n][n]=1;for(int k=1;k<n;k++)C[n][k]=C[n-1][k-1]+C[n-1][k];}
 for(auto& row:ids)for(auto& x:row)x=-1;
 for(int t=0;t<=O;t++)for(int i=0;i<=t;i++){ids[i][t-i]=inds.size();inds.push_back({i,t-i});}
 corner.resize(inds.size());
 for(int n=0;n<(int)inds.size();n++){
  auto [i,j]=inds[n]; std::vector<long> a(inds.size());
  auto add=[&](int ii,int jj,long v){if(ii>=0&&jj>=0&&ii+jj<=O)a[ids[ii][jj]]+=v;};
  for(int r=1;r<=O-i-j+1;r++){
   if(i){auto z=bn(i,r);add(i+r-1,j,-z);add(i+r,j,2*z);}
   if(j){auto z=bn(j,r);add(i,j+r-1,-z);add(i,j+r,z);}
  }
  add(i+1,j,-1);
  for(int r=0;r<=O-i-j;r++){add(i+r,j+1,-bn(i,r));add(i+1,j+r,-bn(j,r));}
  for(int q=n+1;q<(int)a.size();q++)if(a[q])corner[n].push_back({q,a[q]});
 }
}
template<class R> using Poly=std::array<R,O+1>;
template<class R> struct Star{Poly<R> hi{}; std::array<R,P+1> val{};};
template<class R> R eval(const Poly<R>& p,int d){R z=0;for(int i=O;i>=0;i--)z=z/R(d)+p[i];return z;}
template<class R> R starval(const Star<R>& s,int d){return d<P?s.val[d]:eval(s.hi,d);}
template<class R> struct Prepared{
 std::array<std::array<std::array<R,O+1>,O+1>,P> root{},child{};
 std::array<std::array<R,O+1>,O+1> star{};
 Prepared(){
  for(int d=2;d<P;d++)for(int m=0;m<=O;m++){
   for(int r=1;r<=O-m+1;r++)if(m){auto z=bn(m,r);
    if(m+r-1<=O){root[d][m][m+r-1]-=R(z);child[d][m][m+r-1]-=R(z);}
    if(m+r<=O){root[d][m][m+r]+=R(2*z);child[d][m][m+r]+=R(z);}
   }
   if(m+1<=O)root[d][m][m+1]-=1;
   for(int r=0;r<=O-m;r++){
    root[d][m][m+r]-=R(bn(m,r))/d;
    child[d][m][m+r]-=R(bn(m,r))/d;
   }
  }
  for(int m=0;m<=O;m++){
   for(int r=1;r<=O-m+1;r++)if(m){auto z=bn(m,r);
    if(m+r-1<=O)star[m][m+r-1]-=R(z);
    if(m+r<=O)star[m][m+r]+=R(z);
   }
   if(m+1<=O)star[m][m+1]-=1;
  }
 }
};
template<class R> Poly<R> stripsolve(Poly<R> rhs,const std::array<std::array<R,O+1>,O+1>& mat,R diag){
 Poly<R> c{};
 for(int n=0;n<=O;n++){c[n]=rhs[n]/(diag+mat[n][n]);for(int k=n+1;k<=O;k++)rhs[k]-=c[n]*mat[n][k];}
 return c;
}
template<class R> Star<R> phase(R lam,int bden,const Star<R>& s,const Prepared<R>& pre,const std::array<R,NM>& births){
 R b=R(1)/bden;
 Poly<R> shifted{};
 for(int j=0;j<=O;j++)for(int r=0;r+j<=O;r++)shifted[j+r]+=s.hi[j]*R(bn(j,r));
 std::vector<R> rhs(inds.size());
 for(int j=0;j<=O;j++)rhs[ids[0][j]]+=b*s.hi[j];
 rhs[ids[0][0]]+=births[18];rhs[ids[1][0]]-=2*births[18];
 for(int j=0;j<O;j++)rhs[ids[1][j]]+=shifted[j]-s.hi[j];
 std::vector<R> c(inds.size());
 for(int n=0;n<(int)inds.size();n++){
  auto [i,j]=inds[n]; c[n]=rhs[n]/(lam+2+i+j);
  for(auto t:corner[n])rhs[t.idx]-=c[n]*t.v;
 }
 // Root high, child low strips. Boundary at E=P is corner evaluation.
 std::array<Poly<R>,P+1> hd{};
 for(int n=0;n<(int)inds.size();n++)hd[P][inds[n].i]+=c[n]/powi(R(P),inds[n].j);
 for(int e=P-1;e>=2;e--){
  Poly<R> rr{};rr[0]=births[18]+b*starval(s,e);rr[1]=-2*births[18]+starval(s,e+1)-starval(s,e);
  for(int i=0;i<=O;i++){rr[i]+=(e-1)*hd[e+1][i];if(i<O)rr[i+1]+=hd[e+1][i];}
  hd[e]=stripsolve<R>(rr,pre.root[e],lam+e+1);
 }
 // Child high, root low strips, only D>=bden required.
 std::array<Poly<R>,P+1> he{};
 for(int n=0;n<(int)inds.size();n++)he[P][inds[n].j]+=c[n]/powi(R(P),inds[n].i);
 for(int d=P-1;d>=bden;d--){
  Poly<R> rr{};
  for(int j=0;j<=O;j++)rr[j]=b*s.hi[j]+(shifted[j]-s.hi[j])/d;
  rr[0]+=births[std::min(d,20)-2]*(R(1)-R(2)/d);
  for(int j=0;j<=O;j++){rr[j]+=(d-2)*he[d+1][j];if(j<O)rr[j+1]+=he[d+1][j];}
  // Constant diagonal lambda + D; subtract exterior 1/D separately.
  he[d]=stripsolve<R>(rr,pre.child[d],lam+d-R(1)/d);
 }
 std::array<std::array<R,P+1>,P+1> vv{};
 for(int e=2;e<P;e++)vv[P][e]=eval(hd[e],P);
 for(int d=bden;d<P;d++)vv[d][P]=eval(he[d],P);
 for(int d=P-1;d>=bden;d--)for(int e=P-1;e>=2;e--){
  R source=births[std::min(d,20)-2]*(R(1)-R(2)/d)+b*starval(s,e)+(starval(s,e+1)-starval(s,e))/d;
  vv[d][e]=(source+(R(d-2)+R(1)/e)*vv[d+1][e]+(R(e-1)+R(1)/d)*vv[d][e+1])/(lam+d+e-1-R(1)/d);
 }
 Star<R> out;out.hi=hd[2];for(int d=bden;d<P;d++)out.val[d]=vv[d][2];return out;
}
template<class R> std::array<Star<R>,NM> step(const std::array<Star<R>,NM>& old,const Prepared<R>& pre){
 std::array<Star<R>,NM> result;
 std::array<R,NM> births;for(int bi=0;bi<NM;bi++)births[bi]=trigger_mode&&bi>0?old[bi].val[2]:R(1);
 for(int ai=0;ai<NM;ai++){
  R lam=R(99)/175+R(1)/(ai+2);
  std::array<Star<R>,NM> g;
  for(int bi=0;bi<NM;bi++)g[bi]=phase(lam,bi+2,old[bi],pre,births);
  Poly<R> rr{};
  rr=g[18].hi;rr[0]+=births[18];
  for(int i=O;i>=1;i--)rr[i]-=(i==1?births[18]:R(0))+g[18].hi[i-1];
  result[ai].hi=stripsolve<R>(rr,pre.star,lam+1);
  result[ai].val[P]=eval(result[ai].hi,P);
  for(int d=P-1;d>=2;d--){int bi=std::min(d,20)-2;
   R forcing=(R(1)-R(1)/d)*(births[bi]+g[bi].val[d]);
   result[ai].val[d]=(forcing+(d-1)*result[ai].val[d+1])/(lam+d-R(1)/d);
  }
 }
 return result;
}
template<class R> R discrepancy(const std::array<Star<R>,NM>& a,const std::array<Star<R>,NM>& b){
 R z=0;for(int i=0;i<NM;i++){for(int d=2;d<P;d++)z=std::max(z,R(abs(a[i].val[d]-b[i].val[d])));
 R hh=0;for(int j=0;j<=O;j++)hh+=abs(a[i].hi[j]-b[i].hi[j])/powi(R(P),j);z=std::max(z,hh);}return z;
}
int main(int argc,char** argv){trigger_mode=argc>1&&std::string(argv[1])=="trigger";mpf_set_default_prec(300);setup();auto start=std::chrono::steady_clock::now();
 Prepared<long double> fast;std::array<Star<long double>,NM> s{};
 for(int k=0;k<(trigger_mode?50:35);k++){auto next=step(s,fast);if(k%5==4)std::cerr<<"fast "<<k+1<<" "<<std::setprecision(5)<<discrepancy(s,next)<<"\n";s=next;}
 Prepared<Big> precise;std::array<Star<Big>,NM> ss;
 for(int i=0;i<NM;i++){for(int d=2;d<=P;d++)ss[i].val[d]=Big(double(s[i].val[d]));for(int j=0;j<=O;j++)ss[i].hi[j]=Big(double(s[i].hi[j]));}
 for(int k=0;k<(trigger_mode?70:24);k++){auto next=step(ss,precise);std::cerr<<"precise "<<k+1<<" "<<std::setprecision(6)<<discrepancy(ss,next)<<"\n";ss=std::move(next);}
 auto output_dir=std::filesystem::path(argv[0]).parent_path();
 std::ofstream out(output_dir/(trigger_mode?"coupled_cap2_trigger_stars.txt":"coupled_cap2_stars.txt"));out<<std::setprecision(72);
 out<<O<<" "<<P<<"\n";
 for(int ai=0;ai<NM;ai++){out<<ai+2<<"\n";for(auto z:ss[ai].hi)out<<z<<"\n";for(int d=2;d<P;d++)out<<ss[ai].val[d]<<"\n";}
 std::cout<<std::setprecision(60)<<"mark2 "<<ss[0].val[2]<<"\nmark20 "<<ss[18].val[2]<<"\n";
 std::cerr<<"seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"\n";
}
