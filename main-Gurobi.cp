// RIPMSP full research code: ONE FILE, C++14.
// Solver: Gurobi 11.0.3. Copy this entire file into your already working Xcode
// C++ Command Line Tool target as main.cpp (replace the original contents).
// Default (Command+R, no arguments): run built-in TC/MC cross-model tests.
// CLI (--instance absolute/path/to/instance.txt): full research methods + CSV.
// Generated from prior RIPMSP research suite; original user CPLEX .cp files
// remain unchanged and are included separately in the package.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rpm {
constexpr double INF=1e25;
struct Instance { int n=0,m=0; double C=0; std::vector<double> p,d;
 void check() const {if(n<1||m<1||m>n||C<=0||int(p.size())!=n||int(d.size())!=n) throw std::runtime_error("invalid dimensions");
  for(int j=0;j<n;++j) if(!(p[j]>0 && d[j]>=0 && d[j]<p[j])) throw std::runtime_error("require p>0, 0<=delta<p"); }
 bool integer_data() const {auto check=[](double v){return std::abs(v-std::round(v))<1e-8;}; if(!check(C))return false; for(int j=0;j<n;++j)if(!check(p[j])||!check(d[j]))return false;return true;}
};
inline Instance read_instance(const std::string& fn){std::ifstream f(fn);if(!f)throw std::runtime_error("cannot open "+fn);std::string line;std::vector<std::string> rows;
 while(std::getline(f,line)){auto pos=line.find('#');if(pos!=std::string::npos)line=line.substr(0,pos);if(line.find_first_not_of(" \r\t")==std::string::npos)continue;rows.push_back(line);}
 if(rows.empty())throw std::runtime_error("empty input");Instance a;{std::istringstream ss(rows[0]);if(!(ss>>a.n>>a.m>>a.C))throw std::runtime_error("first line must be n m C");}
 if(int(rows.size())!=a.n+1)throw std::runtime_error("expected n rows of p delta");for(int j=0;j<a.n;++j){double p,d;std::istringstream ss(rows[j+1]);if(!(ss>>p>>d))throw std::runtime_error("invalid p delta row");a.p.push_back(p);a.d.push_back(d);}a.check();return a;}
using Terms=std::vector<std::pair<int,double>>;
struct Variable {double lb=0,ub=INF,obj=0;char type='C';std::string name;};
struct Constraint {Terms t;char sense='L';double rhs=0;std::string name;};
struct Model {std::vector<Variable> v;std::vector<Constraint> c;double obj_constant=0;
 int var(const std::string& name,double lb=0,double ub=INF,char type='C',double obj=0){int id=int(v.size());v.push_back({lb,ub,obj,type,name});return id;}
 void row(Terms t,char sense,double rhs,const std::string& name=""){c.push_back({std::move(t),sense,rhs,name});}
};
struct Options {double seconds=900,tol=1e-6;int threads=1,seed=20260915,max_iterations=10000;bool quiet=true;};
struct Result {std::string status="UNKNOWN",note="";bool incumbent=false,certified=false,validated=false;
 double objective=INF,bound=-INF,runtime=0,gap=INF,cpu_sec=0;
 double bd_init_sec=0,bd_root_sec=0,bd_master_sec=0;
 int bd_root_solves=0,bd_integer_solves=0,bd_root_cuts=0,bd_integer_cuts=0;
 std::vector<double> values;long long nodes=0;int iterations=0,cuts=0;};
Result solve(const Model&,const Options&,const std::vector<double>* start=nullptr);
std::string solver_name();
inline double elapsed(std::chrono::steady_clock::time_point t){return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();}
struct Built {Model model;std::vector<std::vector<int>> x,c;std::vector<int> t,y;std::vector<std::vector<int>> w;int z=-1,eta=-1;};
Built make_milp(const Instance&,bool mc,bool discrete,bool relax_x=false);
Built make_d_milp(const Instance&,bool mc,bool discrete,bool relax_x=false);
Built make_c_milp(const Instance&,bool relax_x=false);
Built make_bd_master(const Instance&,const std::vector<std::vector<int>>&,bool relax_x=false,
                     bool capacity_bound=true,bool symmetry=true);
Built make_cap(const Instance&,double cap);
Built make_dgc_interval(const Instance&,int k);
std::vector<int> lpt(const Instance&,double cap,bool local_improve=true);
bool valid_assignment(const Instance&,const std::vector<int>&);
double tc_assignment(const Instance&,const std::vector<int>&);
double mc_assignment(const Instance&,const std::vector<int>&);
std::vector<double> recover_tc(const Instance&,const std::vector<int>&);
std::vector<double> recover_mc(const Instance&,const std::vector<int>&,double z);
std::vector<int> get_assignment(const Instance&,const std::vector<std::vector<int>>&,const Result&);
std::vector<int> overloaded_subset(const Instance&,const std::vector<double>&,const std::vector<std::vector<int>>&);
double cut_violation(const Instance&,const std::vector<double>&,double eta,const std::vector<std::vector<int>>&,const std::vector<int>&);
struct AlgorithmResult {Result r;std::vector<int> assignment;std::vector<double> compression;};
AlgorithmResult direct(const Instance&,std::string method,bool mc,bool discrete,const Options&);
AlgorithmResult bd_sum(const Instance&,const Options&,bool root_separation=false);
AlgorithmResult bd_sum_variant(const Instance&,const Options&,bool capacity_bound,
                               bool initial_assignment,bool symmetry,bool root_separation);
AlgorithmResult dps_mc(const Instance&,const Options&);
AlgorithmResult dgc_mc(const Instance&,const Options&);
AlgorithmResult hmax(const Instance&,const Options&,bool discrete);
AlgorithmResult bdmax(const Instance&,const Options&,bool discrete);
AlgorithmResult matheuristic(const Instance&,const Options&,bool discrete);
void write_lp(const Model&,const std::string&);
}

namespace rpm {
static std::vector<std::vector<int>> array(Model &a,int m,int n,const std::string& prefix,double lb,double ub,char type,double cost=0){
 std::vector<std::vector<int>> r(m,std::vector<int>(n));for(int i=0;i<m;i++)for(int j=0;j<n;j++)r[i][j]=a.var(prefix+"_"+std::to_string(i)+"_"+std::to_string(j),lb,ub,type,cost);return r;
}
static void assignment_rows(Built& b,const Instance&a){for(int j=0;j<a.n;j++){Terms t;for(int i=0;i<a.m;i++)t.push_back({b.x[i][j],1});b.model.row(t,'E',1,"assign_"+std::to_string(j));}}
Built make_milp(const Instance&a,bool mc,bool discrete,bool relax_x){Built b; auto &q=b.model;b.x=array(q,a.m,a.n,"x",0,1,relax_x?'C':'B');
 for(int j=0;j<a.n;j++)b.t.push_back(q.var("pt_"+std::to_string(j),a.p[j]-a.d[j],a.p[j],discrete?'I':'C',mc?0:-1));
 b.w=array(q,a.m,a.n,"w",0,INF,'C');assignment_rows(b,a); if(mc){b.z=q.var("z",0,INF,'C',1);for(int j=0;j<a.n;j++)q.row({{b.z,1},{b.t[j],1}},'G',a.p[j],"peak_"+std::to_string(j));}else q.obj_constant=std::accumulate(a.p.begin(),a.p.end(),0.0);
 for(int i=0;i<a.m;i++){Terms load;for(int j=0;j<a.n;j++){
 int x=b.x[i][j],t=b.t[j],w=b.w[i][j];double p=a.p[j],d=a.d[j];
 q.row({{w,1},{x,-p}},'L',0);q.row({{w,1},{x,-(p-d)}},'G',0);
 q.row({{w,1},{t,-1}},'L',0);q.row({{w,1},{t,-1},{x,-p}},'G',-p);
 load.push_back({w,1});}q.row(load,'L',a.C,"load_"+std::to_string(i));}return b;}
Built make_d_milp(const Instance&a,bool mc,bool discrete,bool relax_x){Built b;auto&q=b.model;b.x=array(q,a.m,a.n,"x",0,1,relax_x?'C':'B');b.c=array(q,a.m,a.n,"c",0,INF,discrete?'I':'C',mc?0:1);assignment_rows(b,a);
 if(mc){b.z=q.var("z",0,INF,'C',1);for(int j=0;j<a.n;j++){Terms t{{b.z,-1}};for(int i=0;i<a.m;i++)t.push_back({b.c[i][j],1});q.row(t,'L',0,"max_"+std::to_string(j));}}
 for(int i=0;i<a.m;i++){Terms load;for(int j=0;j<a.n;j++){
 load.push_back({b.x[i][j],a.p[j]});load.push_back({b.c[i][j],-1});q.row({{b.c[i][j],1},{b.x[i][j],-a.d[j]}},'L',0,"cap_"+std::to_string(i)+"_"+std::to_string(j));}
 q.row(load,'L',a.C,"load_"+std::to_string(i));}return b;}
Built make_c_milp(const Instance&a,bool relax_x){Built b;auto&q=b.model;b.x=array(q,a.m,a.n,"x",0,1,relax_x?'C':'B');assignment_rows(b,a);for(int i=0;i<a.m;i++){
 int y=q.var("y_"+std::to_string(i),0,INF,'C',1);b.y.push_back(y);Terms load,over{{y,-1}};for(int j=0;j<a.n;j++){
 load.push_back({b.x[i][j],a.p[j]-a.d[j]});over.push_back({b.x[i][j],a.p[j]});}
 q.row(load,'L',a.C,"full_"+std::to_string(i));q.row(over,'L',a.C,"over_"+std::to_string(i));}return b;}
Built make_bd_master(const Instance&a,const std::vector<std::vector<int>>&cuts,
                      bool relax_x,bool capacity_bound,bool symmetry){
 Built b;auto&q=b.model;b.x=array(q,a.m,a.n,"x",0,1,relax_x?'C':'B');assignment_rows(b,a);
 const double P=std::accumulate(a.p.begin(),a.p.end(),0.0);
 b.eta=q.var("eta",capacity_bound?std::max(0.0,P-a.m*a.C):0.0,INF,'C',1);
 for(int i=0;i<a.m;i++){Terms t;for(int j=0;j<a.n;j++)t.push_back({b.x[i][j],a.p[j]-a.d[j]});
   q.row(t,'L',a.C,"full_"+std::to_string(i));}
 if(symmetry){
   // Valid for identical machines: relabel machines by NON-INCREASING ORIGINAL load.
   for(int i=0;i<a.m-1;i++){
     Terms t;for(int j=0;j<a.n;j++){
       t.push_back({b.x[i][j],a.p[j]});t.push_back({b.x[i+1][j],-a.p[j]});}
     q.row(t,'G',0,"sym_original_load_"+std::to_string(i));
   }
 }
 for(size_t k=0;k<cuts.size();k++){
   Terms t{{b.eta,-1}};for(int i:cuts[k])for(int j=0;j<a.n;j++)t.push_back({b.x[i][j],a.p[j]});
   q.row(t,'L',a.C*cuts[k].size(),"benders_"+std::to_string(k));}
 return b;}
Built make_cap(const Instance&a,double cap){Built b;auto&q=b.model;b.x=array(q,a.m,a.n,"x",0,1,'B');assignment_rows(b,a);for(int i=0;i<a.m;i++){
 Terms t;for(int j=0;j<a.n;j++)t.push_back({b.x[i][j],a.p[j]-std::min(a.d[j],cap)});q.row(t,'L',a.C,"capload_"+std::to_string(i));}return b;}
Built make_dgc_interval(const Instance&a,int k){if(k<1)throw std::runtime_error("DGC expects k>=1");Built b;auto&q=b.model;b.x=array(q,a.m,a.n,"x",0,1,'B');assignment_rows(b,a);b.z=q.var("z",k-1,k,'C',1);
 b.w.assign(a.m,std::vector<int>(a.n,-1));
 for(int i=0;i<a.m;i++){
 Terms t;for(int j=0;j<a.n;j++){
 const int x=b.x[i][j];if(a.d[j]<=k-1){t.push_back({x,a.p[j]-a.d[j]});continue;}
 int u=q.var("u_"+std::to_string(i)+"_"+std::to_string(j),0,INF,'C');b.w[i][j]=u;
 t.push_back({x,a.p[j]});t.push_back({u,-1});
 q.row({{u,1},{x,-double(k-1)}},'G',0);q.row({{u,1},{x,-double(k)}},'L',0);
 q.row({{u,1},{b.z,-1},{x,-double(k)}},'G',-double(k));
 q.row({{u,1},{b.z,-1},{x,-double(k-1)}},'L',-double(k-1));
 }q.row(t,'L',a.C,"load_"+std::to_string(i));}return b;}
void write_lp(const Model&a,const std::string&file){std::ofstream f(file);if(!f)throw std::runtime_error("cannot write LP file");f<<std::setprecision(14)<<"Minimize\n objective:";
 for(size_t k=0;k<a.v.size();k++)if(a.v[k].obj)f<<" "<<(a.v[k].obj>=0?"+":"-")<<" "<<std::abs(a.v[k].obj)<<" "<<a.v[k].name;
 f<<"\nSubject To\n";for(size_t i=0;i<a.c.size();i++){const auto&r=a.c[i];f<<" r"<<i<<":";for(const auto& term:r.t){const int v=term.first;const double w=term.second;f<<" "<<(w>=0?"+":"-")<<" "<<std::abs(w)<<" "<<a.v[v].name;}
 f<<" "<<(r.sense=='E'?"=":r.sense=='G'?">=":"<=")<<" "<<r.rhs<<"\n";}
 f<<"Bounds\n";for(const auto&v:a.v)f<<" "<<v.lb<<" <= "<<v.name<<" <= "<<v.ub<<"\n";
 f<<"Generals\n";for(const auto&v:a.v)if(v.type=='I')f<<" "<<v.name<<"\n";f<<"Binaries\n";for(const auto&v:a.v)if(v.type=='B')f<<" "<<v.name<<"\n";f<<"End\n";}
}

#include <set>
namespace rpm {
static constexpr double EPS=1e-6;
static double max_delta(const Instance&a){return *std::max_element(a.d.begin(),a.d.end());}
static double total_p(const Instance&a){return std::accumulate(a.p.begin(),a.p.end(),0.0);}
static bool finite(double x){return std::isfinite(x)&&std::abs(x)<INF/2;}
static double lpt_makespan(const Instance&a,const std::vector<int>&as,double cap){std::vector<double> L(a.m,0);for(int j=0;j<a.n;j++)L[as[j]]+=a.p[j]-std::min(a.d[j],cap);return *std::max_element(L.begin(),L.end());}
std::vector<int> lpt(const Instance&a,double cap,bool improve){
 std::vector<int> order(a.n),as(a.n,-1);std::iota(order.begin(),order.end(),0);
 auto q=[&](int j){return a.p[j]-std::min(cap,a.d[j]);};
 std::stable_sort(order.begin(),order.end(),[&](int j,int k){if(std::abs(q(j)-q(k))>1e-9)return q(j)>q(k);return j<k;});
 std::vector<double> L(a.m,0);for(int j:order){int i=int(std::min_element(L.begin(),L.end())-L.begin());as[j]=i;L[i]+=q(j);}
 if(!improve)return as;
 for(int step=0;step<30;step++){
  double best=*std::max_element(L.begin(),L.end()),target=best;int movej=-1,movei=-1,swapj=-1;
  for(int j=0;j<a.n;j++){int old=as[j];for(int i=0;i<a.m;i++)if(i!=old){L[old]-=q(j);L[i]+=q(j);
   double mx=*std::max_element(L.begin(),L.end());if(mx<target-1e-8){target=mx;movej=j;movei=i;swapj=-1;}
   L[old]+=q(j);L[i]-=q(j);}}
  if(movej<0){int capj=std::min(a.n,75);for(int j=0;j<capj;j++)for(int k=j+1;k<capj;k++)if(as[j]!=as[k]){
   int i=as[j],h=as[k];L[i]+=q(k)-q(j);L[h]+=q(j)-q(k);double mx=*std::max_element(L.begin(),L.end());
   if(mx<target-1e-8){target=mx;movej=j;swapj=k;}L[i]+=q(j)-q(k);L[h]+=q(k)-q(j);}}
  if(movej<0)break;
  if(swapj>=0){int i=as[movej],h=as[swapj];L[i]+=q(swapj)-q(movej);L[h]+=q(movej)-q(swapj);std::swap(as[movej],as[swapj]);}
  else{int old=as[movej];L[old]-=q(movej);L[movei]+=q(movej);as[movej]=movei;}
 }return as;
}
static std::vector<double> loads(const Instance&a,const std::vector<int>&as,bool full=false){std::vector<double>L(a.m,0);if(as.size()!=size_t(a.n))return {};for(int j=0;j<a.n;j++){
 if(as[j]<0||as[j]>=a.m)return {};L[as[j]]+=a.p[j]-(full?a.d[j]:0.0);}return L;}
bool valid_assignment(const Instance&a,const std::vector<int>&as){auto L=loads(a,as,true);if(L.size()!=size_t(a.m))return false;for(double v:L)if(v>a.C+1e-5)return false;return true;}
double tc_assignment(const Instance&a,const std::vector<int>&as){if(!valid_assignment(a,as))return INF;auto L=loads(a,as);double q=0;for(double v:L)q+=std::max(0.0,v-a.C);return q;}
double mc_assignment(const Instance&a,const std::vector<int>&as){if(!valid_assignment(a,as))return INF;auto L=loads(a,as);
 double lo=0,hi=max_delta(a);for(int z=0;z<55;z++){double mid=(lo+hi)/2;std::vector<double> avail(a.m,0);
  for(int j=0;j<a.n;j++)avail[as[j]]+=std::min(a.d[j],mid);
  bool feasible=true;for(int i=0;i<a.m;i++)if(avail[i]+1e-9<std::max(0.0,L[i]-a.C)){feasible=false;break;}
  if(feasible)hi=mid;else lo=mid;}return hi;}
std::vector<double> recover_tc(const Instance&a,const std::vector<int>&as){std::vector<double>c(a.n,0);if(!valid_assignment(a,as))return {};auto L=loads(a,as);
 for(int i=0;i<a.m;i++){double r=std::max(0.0,L[i]-a.C);for(int j=0;j<a.n;j++)if(as[j]==i){c[j]=std::min(a.d[j],r);r=std::max(0.0,r-c[j]);}
 if(r>1e-4)return {}; }return c;}
std::vector<double> recover_mc(const Instance&a,const std::vector<int>&as,double z){std::vector<double>c(a.n,0);if(!valid_assignment(a,as))return {};auto L=loads(a,as);
 for(int i=0;i<a.m;i++){double r=std::max(0.0,L[i]-a.C);for(int j=0;j<a.n;j++)if(as[j]==i){c[j]=std::min(std::min(a.d[j],z),r);r=std::max(0.0,r-c[j]);}
 if(r>1e-5)return {}; }return c;}
std::vector<int> get_assignment(const Instance&a,const std::vector<std::vector<int>>&x,const Result&r){
 if(!r.incumbent||x.size()!=size_t(a.m))return {};std::vector<int>as(a.n,-1);for(int j=0;j<a.n;j++){int best=-1;double v=-1;
 for(int i=0;i<a.m;i++)if(x[i][j]>=0&&x[i][j]<int(r.values.size())&&r.values[x[i][j]]>v){v=r.values[x[i][j]];best=i;}
 if(v<1-1e-4)return {};as[j]=best;}return as;}
std::vector<int> overloaded_subset(const Instance&a,const std::vector<double>&values,const std::vector<std::vector<int>>&x){std::vector<int>A;
 for(int i=0;i<a.m;i++){double L=0;for(int j=0;j<a.n;j++)L+=a.p[j]*values.at(x[i][j]);if(L>a.C+1e-8)A.push_back(i);}return A;}
double cut_violation(const Instance&a,const std::vector<double>&values,double eta,const std::vector<std::vector<int>>&x,const std::vector<int>&A){double v=-eta;
 for(int i:A){v-=a.C;for(int j=0;j<a.n;j++)v+=a.p[j]*values.at(x[i][j]);}return v;}
static bool validate(const Instance&a,const std::vector<int>&as,const std::vector<double>&c,bool mc,bool discrete,double reported){
 if(!valid_assignment(a,as)||c.size()!=size_t(a.n))return false;std::vector<double>L(a.m,0);double S=0,z=0;
 for(int j=0;j<a.n;j++){if(c[j]<-1e-4||c[j]>a.d[j]+1e-4||(discrete&&std::abs(c[j]-std::round(c[j]))>1e-4))return false;
 L[as[j]]+=a.p[j]-c[j];S+=c[j];z=std::max(z,c[j]);}
 for(double v:L)if(v>a.C+1e-4)return false;
 return std::abs((mc?z:S)-reported)<=1e-3*std::max(1.0,std::abs(reported));}
static void finish(AlgorithmResult&out,const Instance&a,bool mc,bool discrete){auto&r=out.r;
 if(r.incumbent){r.validated=validate(a,out.assignment,out.compression,mc,discrete,r.objective);
  if(!r.validated){r.note+=" [solution validation failed]";r.certified=false;r.status="INVALID_SOLUTION";}}
 if(r.incumbent&&finite(r.bound))r.gap=std::max(0.0,(r.objective-r.bound)/std::max(1.0,std::abs(r.objective)));}
static void recover_direct(const Instance&a,const Built&b,bool mc,bool discrete,AlgorithmResult&out){if(!out.r.incumbent)return;
 out.assignment=get_assignment(a,b.x,out.r);if(out.assignment.empty())return;
 out.compression.resize(a.n);if(!b.c.empty()){for(int j=0;j<a.n;j++)for(int i=0;i<a.m;i++)out.compression[j]+=out.r.values.at(b.c[i][j]);}
 else if(!b.t.empty()){for(int j=0;j<a.n;j++)out.compression[j]=a.p[j]-out.r.values.at(b.t[j]);}
 else out.compression=recover_tc(a,out.assignment);
 finish(out,a,mc,discrete);}
AlgorithmResult direct(const Instance&a,std::string method,bool mc,bool discrete,const Options&opt){
 AlgorithmResult out;Built b;if(method=="milp")b=make_milp(a,mc,discrete);else if(method=="d_milp")b=make_d_milp(a,mc,discrete);
 else if(method=="c_milp"&&!mc)b=make_c_milp(a);else throw std::runtime_error("incompatible direct method/objective");
 out.r=solve(b.model,opt);recover_direct(a,b,mc,discrete,out);return out;}
static AlgorithmResult feasible_at(const Instance&a,double cap,const Options&opt){AlgorithmResult out;Built b=make_cap(a,cap);out.r=solve(b.model,opt);
 if(out.r.incumbent){out.assignment=get_assignment(a,b.x,out.r);if(out.assignment.empty()||lpt_makespan(a,out.assignment,cap)>a.C+1e-4){out.r.status="INVALID_CAP_WITNESS";out.r.certified=false;out.r.incumbent=false;}}
 return out;}
static bool has_cut(const std::vector<std::vector<int>>&cuts,const std::vector<int>&A){return std::find(cuts.begin(),cuts.end(),A)!=cuts.end();}
AlgorithmResult bd_sum_variant(const Instance&a,const Options&opt,
                                   bool capacity_bound,bool initial_assignment,
                                   bool symmetry,bool root_separation){
 const auto t0=std::chrono::steady_clock::now();AlgorithmResult out;
 std::vector<std::vector<int>> cuts;
 double UB=INF,LB=capacity_bound?std::max(0.0,total_p(a)-a.m*a.C):0.0;
 std::vector<int>best;int loops=0;
 if(initial_assignment){
   const auto tb=std::chrono::steady_clock::now();
   auto init=lpt(a,max_delta(a));
   if(valid_assignment(a,init)){
     UB=tc_assignment(a,init);best=init;
     if(symmetry){
       std::vector<double> L(a.m,0.0);for(int j=0;j<a.n;j++)L[best[j]]+=a.p[j];
       std::vector<int> ids(a.m),new_id(a.m);std::iota(ids.begin(),ids.end(),0);
       std::stable_sort(ids.begin(),ids.end(),[&](int i,int k){return L[i]>L[k];});
       for(int i=0;i<a.m;i++)new_id[ids[i]]=i;
       for(int &machine:best)machine=new_id[machine];
     }
   }
   out.r.bd_init_sec=elapsed(tb);
 }
 if(root_separation){
   const auto root_start=std::chrono::steady_clock::now();
   for(int round=0;round<120;round++){
     double rem=opt.seconds-elapsed(t0);if(rem<0.01)break;
     Options sub=opt;sub.seconds=std::min(rem,std::max(.05,opt.seconds*.15));
     Built b=make_bd_master(a,cuts,true,capacity_bound,symmetry);
     Result r=solve(b.model,sub);
     loops++;out.r.bd_root_solves++;out.r.nodes+=r.nodes;
     if(!r.incumbent)break;
     auto A=overloaded_subset(a,r.values,b.x);
     double viol=cut_violation(a,r.values,r.values.at(b.eta),b.x,A);
     if(viol<=1e-7||has_cut(cuts,A))break;
     cuts.push_back(std::move(A));out.r.bd_root_cuts++;
   }
   out.r.bd_root_sec=elapsed(root_start);
 }
 while(loops<opt.max_iterations){
   double rem=opt.seconds-elapsed(t0);if(rem<.01)break;
   Built b=make_bd_master(a,cuts,false,capacity_bound,symmetry);
   Options sub=opt;sub.seconds=rem;
   std::vector<double> warm(b.model.v.size(),std::numeric_limits<double>::quiet_NaN());
   const std::vector<double>* warm_ptr=nullptr;
   if(!best.empty()){
     for(int j=0;j<a.n;j++)for(int i=0;i<a.m;i++)
       warm[b.x[i][j]]=(best[j]==i?1.0:0.0);
     warm[b.eta]=UB;warm_ptr=&warm;
   }
   const auto master_start=std::chrono::steady_clock::now();
   Result r=solve(b.model,sub,warm_ptr);
   out.r.bd_master_sec+=elapsed(master_start);
   out.r.bd_integer_solves++;out.r.nodes+=r.nodes;loops++;
   if(finite(r.bound))LB=std::max(LB,r.bound);
   if(r.incumbent){
     auto as=get_assignment(a,b.x,r);
     if(!as.empty()&&valid_assignment(a,as)){
       double Q=tc_assignment(a,as);
       if(Q<UB){UB=Q;best=as;}
       auto A=overloaded_subset(a,r.values,b.x);
       double viol=Q-r.values.at(b.eta);
       if(r.certified && viol<=std::max(1e-6,opt.tol*std::max(1.,std::abs(Q)))){
         LB=std::max(LB,r.objective);out.r.certified=true;break;}
       if(viol>1e-6&&!has_cut(cuts,A)){
         cuts.push_back(std::move(A));out.r.bd_integer_cuts++;
         if(finite(UB)&&UB-LB<=opt.tol*std::max(1.,UB)){
           out.r.certified=true;break;}
         continue;
       }
     }
   }
   if(r.status=="INFEASIBLE" && r.certified){
     // A valid primal witness and a globally infeasible master cannot coexist.
     if(!best.empty()){
       out.r.status="ERROR_INCONSISTENT_INFEASIBILITY";out.r.certified=false;
     }else{out.r.status="INFEASIBLE";out.r.certified=true;}
     break;
   }
   if(finite(UB)&&UB-LB<=opt.tol*std::max(1.,UB)){
     out.r.certified=true;break;}
   if(r.status=="TIME_LIMIT"||r.status=="ERROR"||!r.incumbent)break;
   break; // no new cut / no valid certificate: stop with bounds
 }
 out.r.iterations=loops;out.r.cuts=int(cuts.size());out.r.runtime=elapsed(t0);
 if(!best.empty()){
   out.assignment=best;out.compression=recover_tc(a,best);
   out.r.incumbent=true;out.r.objective=UB;}
 if(finite(LB))out.r.bound=LB;
 if(out.r.certified&&out.r.incumbent)out.r.status="OPTIMAL";
 else if(out.r.status=="UNKNOWN")
   out.r.status=out.r.incumbent?"TIME_LIMIT_OR_STOPPED":"NO_INCUMBENT";
 out.r.note=std::string("BD configuration: capacity=")+(capacity_bound?"1":"0")+
    ";initial="+(initial_assignment?"1":"0")+
    ";symmetry="+(symmetry?"1":"0")+
    ";root="+(root_separation?"1":"0");
 finish(out,a,false,false);return out;
}
AlgorithmResult bd_sum(const Instance&a,const Options&opt,bool root_separation){
 return bd_sum_variant(a,opt,true,true,true,root_separation);
}
AlgorithmResult hmax(const Instance&a,const Options&opt,bool discrete){auto t0=std::chrono::steady_clock::now();AlgorithmResult out;
 double lo=0,hi=max_delta(a),best=INF;std::vector<int> winner;
 for(int attempt=0;attempt<45&&elapsed(t0)<opt.seconds;attempt++){
  double cap=(attempt==0?hi:(lo+hi)/2);auto as=lpt(a,cap);bool good=valid_assignment(a,as)&&lpt_makespan(a,as,cap)<=a.C+1e-6;
  if(good){double z=mc_assignment(a,as);if(discrete)z=std::ceil(z-1e-8);if(z<best){winner=as;best=z;}
   hi=std::min(hi,cap);if(attempt==0&&cap<=1e-8)break;}
  else lo=std::max(lo,cap);
  if(hi-lo< (discrete?1.0:1e-6))break;
 }
 if(!winner.empty()){out.assignment=winner;out.compression=recover_mc(a,winner,best);out.r.incumbent=true;out.r.objective=best;}
 out.r.status=out.r.incumbent?"HEURISTIC_FEASIBLE":"NO_INCUMBENT";out.r.runtime=elapsed(t0);finish(out,a,true,discrete);return out;}
AlgorithmResult bdmax(const Instance&a,const Options&opt,bool discrete){auto t0=std::chrono::steady_clock::now();Options tc=opt;tc.seconds=std::max(.001,opt.seconds*.55);
 auto base=bd_sum(a,tc,false);AlgorithmResult out;std::vector<int>as=base.assignment;
 if(as.empty())as=lpt(a,max_delta(a));if(!valid_assignment(a,as)){out.r.status="NO_INCUMBENT";out.r.runtime=elapsed(t0);return out;}
 double best=mc_assignment(a,as);if(discrete)best=std::ceil(best-1e-8);auto winner=as;
 int cap=std::min(a.n,55);for(int round=0;round<3&&elapsed(t0)<opt.seconds;round++){
  bool changed=false;for(int j=0;j<cap&&elapsed(t0)<opt.seconds;j++){
   for(int i=0;i<a.m&&elapsed(t0)<opt.seconds;i++)if(i!=as[j]){int old=as[j];as[j]=i;if(valid_assignment(a,as)){
    double z=mc_assignment(a,as);if(discrete)z=std::ceil(z-1e-8);
    if(z<best-1e-6){best=z;winner=as;changed=true;}}
    as[j]=old;}}
  if(!changed)break;as=winner;}
 out.assignment=winner;out.compression=recover_mc(a,winner,best);out.r.incumbent=true;out.r.objective=best;out.r.status="HEURISTIC_FEASIBLE";
 out.r.runtime=elapsed(t0);out.r.cuts=base.r.cuts;finish(out,a,true,discrete);return out;}
static int necessary_lb(const Instance&a){int maximum=int(std::llround(max_delta(a)));double extra=std::max(0.0,total_p(a)-a.m*a.C);
 for(int k=0;k<=maximum;k++){double available=0;bool good=true;for(int j=0;j<a.n;j++){
 available+=std::min(a.d[j],double(k));if(a.p[j]-std::min(a.d[j],double(k))>a.C+1e-7)good=false;}
 if(good&&available+1e-7>=extra)return k;}return maximum+1;}
AlgorithmResult dps_mc(const Instance&a,const Options&opt){auto t0=std::chrono::steady_clock::now();AlgorithmResult out;
 if(!a.integer_data()){out.r.status="ERROR";out.r.note="DPS requires integer p,delta,C";return out;}
 int lo=necessary_lb(a),hi=int(std::llround(max_delta(a)));out.r.bound=lo;
 if(lo>hi){out.r.status="INFEASIBLE";out.r.certified=true;out.r.runtime=elapsed(t0);return out;}
 int calls=0;std::vector<int>best;
 auto H=lpt(a,hi);if(valid_assignment(a,H)){best=H;hi=std::min(hi,int(std::ceil(mc_assignment(a,H)-1e-8)));}
 if(best.empty()){
  Options s=opt;s.seconds=std::max(.001,opt.seconds-elapsed(t0));auto a0=feasible_at(a,hi,s);calls++;
  if(a0.r.status=="INFEASIBLE"){out.r.status="INFEASIBLE";out.r.certified=true;out.r.runtime=elapsed(t0);out.r.iterations=calls;return out;}
  if(a0.assignment.empty()){out.r.status="UNRESOLVED_FULL_COMPRESSION";out.r.runtime=elapsed(t0);out.r.iterations=calls;return out;}
  best=a0.assignment;hi=std::min(hi,int(std::ceil(mc_assignment(a,best)-1e-8)));}
 while(lo<hi&&calls<opt.max_iterations){double rem=opt.seconds-elapsed(t0);if(rem<.01)break;
  int mid=lo+(hi-lo)/2;Options sub=opt;sub.seconds=rem;auto trial=feasible_at(a,mid,sub);calls++;
  if(!trial.assignment.empty()){best=trial.assignment;int k=int(std::ceil(mc_assignment(a,best)-1e-8));hi=std::min(mid,k);}
  else if(trial.r.status=="INFEASIBLE")lo=mid+1;
  else break;}
 out.r.iterations=calls;out.r.bound=lo;out.r.runtime=elapsed(t0);
 if(!best.empty()){out.assignment=best;out.r.incumbent=true;out.r.objective=hi;out.compression=recover_mc(a,best,double(hi));}
 out.r.certified=(out.r.incumbent&&lo==hi);out.r.status=out.r.certified?"OPTIMAL":out.r.incumbent?"TIME_LIMIT_OR_STOPPED":"NO_INCUMBENT";
 finish(out,a,true,true);return out;}
AlgorithmResult dgc_mc(const Instance&a,const Options&opt){auto t0=std::chrono::steady_clock::now();AlgorithmResult out;
 if(!a.integer_data()){out.r.status="ERROR";out.r.note="DGC requires integer input data";return out;}
 Options sub=opt;sub.seconds=std::max(.001,opt.seconds*.30);auto d=dps_mc(a,sub);
 if(d.r.certified && d.r.status=="INFEASIBLE"){out.r.status="INFEASIBLE";out.r.certified=true;out.r.runtime=elapsed(t0);out.r.note="Certified infeasible at full discrete compression";return out;}
 if(!d.r.certified||!d.r.incumbent){out.r.status="DISCRETE_STAGE_UNRESOLVED";out.r.note="No valid DGC interval without a proved discrete optimum";
  out.r.runtime=elapsed(t0);out.assignment=d.assignment;if(d.r.incumbent){out.r.incumbent=true;out.r.objective=mc_assignment(a,d.assignment);out.compression=recover_mc(a,d.assignment,out.r.objective);}
  if(finite(d.r.bound))out.r.bound=std::max(0.0,d.r.bound-1);finish(out,a,true,false);return out;}
 int k=int(std::llround(d.r.objective));if(k==0){out=d;out.r.runtime=elapsed(t0);return out;}
 double rem=opt.seconds-elapsed(t0);if(rem<.01){out.r.status="TIME_LIMIT";out.r.bound=k-1;out.r.runtime=elapsed(t0);
  out.assignment=d.assignment;out.r.incumbent=true;out.r.objective=mc_assignment(a,d.assignment);
  out.compression=recover_mc(a,d.assignment,out.r.objective);finish(out,a,true,false);return out;}
 Built b=make_dgc_interval(a,k);sub.seconds=rem;out.r=solve(b.model,sub);
 if(out.r.status=="INFEASIBLE"){out.r.status="ERROR_INCONSISTENT_INTERVAL";out.r.certified=false;out.r.note="Certified discrete witness contradicts interval infeasibility";}
 if(out.r.incumbent){out.assignment=get_assignment(a,b.x,out.r);if(!out.assignment.empty())out.compression=recover_mc(a,out.assignment,out.r.objective);}
 else{out.assignment=d.assignment;out.r.incumbent=true;out.r.certified=false;out.r.objective=mc_assignment(a,d.assignment);out.compression=recover_mc(a,d.assignment,out.r.objective);}
 out.r.bound=std::max(out.r.bound,double(k-1));out.r.runtime=elapsed(t0);out.r.iterations=d.r.iterations;
 out.r.note="Certified discrete cap k="+std::to_string(k)+"; continuous interval solved";finish(out,a,true,false);return out;}
static std::vector<double> mc_start(const Instance&a,const Built&b,const std::vector<int>&as,const std::vector<double>&c){std::vector<double>v(b.model.v.size(),std::numeric_limits<double>::quiet_NaN());
 for(int i=0;i<a.m;i++)for(int j=0;j<a.n;j++){v[b.x[i][j]]=as[j]==i?1:0;if(!b.c.empty())v[b.c[i][j]]=as[j]==i?c[j]:0;}
 double z=0;for(double x:c)z=std::max(z,x);if(b.z>=0)v[b.z]=z;return v;}
// R1 three-stage matheuristic, adapted to the D-MILP phase-three formulation.
// Stage 1: a globally valid lower bound from BD_sum.
// Stage 2: H_max and BD_max provide validated feasible assignments.
// Stage 3: a bounded MILP search, followed (if necessary) by a full-range
//          MILP solve to ensure a global certificate is never inferred from
//          a restricted or unresolved search alone.
AlgorithmResult matheuristic(const Instance&a,const Options&opt,bool discrete){
 const auto t0=std::chrono::steady_clock::now();
 AlgorithmResult out;
 Options step=opt;
 step.seconds=std::max(.001,opt.seconds*.12);
 AlgorithmResult tc=bd_sum(a,step,false);
 step.seconds=std::max(.001,opt.seconds*.12);
 AlgorithmResult h=hmax(a,step,discrete);
 step.seconds=std::max(.001,opt.seconds*.18);
 AlgorithmResult bd=bdmax(a,step,discrete);
 AlgorithmResult best;
 if(h.r.validated) best=h;
 if(bd.r.validated && (!best.r.validated || bd.r.objective<best.r.objective-1e-7)) best=bd;
 double global_lb=0.0;
 if(finite(tc.r.bound)){
  global_lb=std::max(0.0,tc.r.bound/a.n);
  if(discrete)global_lb=std::ceil(global_lb-1e-8);
 }
 // A certified bound is not required for the heuristic, but an arbitrary
 // feasible TC objective must never be used as a lower bound for MC.
 const double rem0=opt.seconds-elapsed(t0);
 if(best.r.validated && rem0>.03 && best.r.objective>global_lb+opt.tol){
  const double ub=best.r.objective;
  double mid=(global_lb+ub)/2.0;
  if(discrete)mid=std::floor(mid+1e-8);
  if(mid>=global_lb-1e-8 && mid<ub-1e-8){
   Built low=make_d_milp(a,true,discrete);
   low.model.row({{low.z,1.0}},'G',global_lb,"mc_lb");
   low.model.row({{low.z,1.0}},'L',mid,"mc_low_interval");
   step.seconds=std::min(rem0*.50,std::max(.001,opt.seconds-elapsed(t0)));
   AlgorithmResult trial;trial.r=solve(low.model,step);
   if(trial.r.incumbent){
    trial.assignment=get_assignment(a,low.x,trial.r);
    if(!trial.assignment.empty()){
     trial.compression.assign(a.n,0.0);
     for(int j=0;j<a.n;j++)for(int i=0;i<a.m;i++)trial.compression[j]+=trial.r.values.at(low.c[i][j]);
     finish(trial,a,true,discrete);
    }
    if(trial.r.validated && trial.r.objective<best.r.objective-1e-7)best=trial;
   }
   // If the complete interval [global_lb,mid] has a certified optimal
   // solution, no solution with z>mid can improve it.  This is a GLOBAL
   // certificate, not an interval-local certificate masquerading as one.
   if(trial.r.certified && trial.r.validated){
    out=trial;out.r.bound=out.r.objective;out.r.status="OPTIMAL";
    out.r.note="R1 phase-3 bounded MILP: certified lower interval; upper interval dominated";
    out.r.runtime=elapsed(t0);out.r.iterations=tc.r.iterations;out.r.cuts=tc.r.cuts;
    finish(out,a,true,discrete);return out;
   }
  }
 }
 // Full-range final solve. A solver bound here is globally valid, including
 // when the restricted first stage failed or exhausted its budget.
 double rem=opt.seconds-elapsed(t0);
 if(rem>.01){
  Built full=make_d_milp(a,true,discrete);
  if(global_lb>0)full.model.row({{full.z,1.0}},'G',global_lb,"mc_global_lb");
  step.seconds=rem;
  std::vector<double> start;
  if(best.r.validated) start=mc_start(a,full,best.assignment,best.compression);
  AlgorithmResult exact;exact.r=solve(full.model,step,start.empty()?nullptr:&start);
  if(exact.r.incumbent){
   exact.assignment=get_assignment(a,full.x,exact.r);
   if(!exact.assignment.empty()){
    exact.compression.assign(a.n,0.0);
    for(int j=0;j<a.n;j++)for(int i=0;i<a.m;i++)exact.compression[j]+=exact.r.values.at(full.c[i][j]);
    finish(exact,a,true,discrete);
   }
  }
  if(exact.r.validated && (!best.r.validated || exact.r.objective<best.r.objective-1e-7))best=exact;
  // A global optimality certificate from the final full-domain MILP also
  // applies to the preserved (possibly better) heuristic incumbent, subject
  // to independent feasibility checking.
  if(exact.r.certified && exact.r.validated){
   out=exact;
  }else{
   out=best;
   out.r.certified=false;
   out.r.bound=std::max(global_lb,finite(exact.r.bound)?exact.r.bound:global_lb);
   out.r.status=out.r.validated?"HEURISTIC_FEASIBLE":"NO_INCUMBENT";
   out.r.note="Bounded MILP then full D-MILP; final full solve unresolved";
  }
 }else{
  out=best;out.r.certified=false;out.r.bound=global_lb;
  out.r.status=out.r.validated?"HEURISTIC_FEASIBLE":"NO_INCUMBENT";
  out.r.note="Global time exhausted before full MIP certification";
 }
 out.r.runtime=elapsed(t0);out.r.iterations=tc.r.iterations;out.r.cuts=tc.r.cuts;
 finish(out,a,true,discrete);
 return out;
}
}

#include "gurobi_c++.h"
#include <memory>
namespace rpm {
std::string solver_name(){return "Gurobi";}
Result solve(const Model&a,const Options& opt,const std::vector<double>*start){
 auto clock=std::chrono::steady_clock::now();Result r;
 try{
  GRBEnv env(true);env.set(GRB_IntParam_OutputFlag,opt.quiet?0:1);env.start();GRBModel model(env);
  model.set(GRB_DoubleParam_TimeLimit,std::max(.001,opt.seconds));model.set(GRB_IntParam_Threads,opt.threads);
  model.set(GRB_IntParam_Seed,opt.seed);model.set(GRB_DoubleParam_MIPGap,opt.tol);
  model.set(GRB_DoubleParam_MIPGapAbs,opt.tol);model.set(GRB_DoubleParam_FeasibilityTol,1e-7);
  model.set(GRB_DoubleParam_IntFeasTol,1e-7);
  std::vector<GRBVar> v;v.reserve(a.v.size());GRBLinExpr obj=0;
  for(size_t i=0;i<a.v.size();i++){const auto&t=a.v[i];char type=t.type=='B'?GRB_BINARY:t.type=='I'?GRB_INTEGER:GRB_CONTINUOUS;
   v.push_back(model.addVar(t.lb,t.ub,0,type,t.name));obj+=t.obj*v.back();}
  model.setObjective(obj,GRB_MINIMIZE);
  for(const auto&t:a.c){GRBLinExpr lhs=0;for(const auto &term:t.t) lhs+=term.second*v.at(term.first);
   if(t.sense=='L')model.addConstr(lhs<=t.rhs,t.name);else if(t.sense=='G')model.addConstr(lhs>=t.rhs,t.name);else model.addConstr(lhs==t.rhs,t.name);}
  if(start&&start->size()==v.size())for(size_t j=0;j<v.size();j++)if(std::isfinite((*start)[j]))v[j].set(GRB_DoubleAttr_Start,(*start)[j]);
  model.optimize();int stat=model.get(GRB_IntAttr_Status);int sol=model.get(GRB_IntAttr_SolCount);r.nodes=static_cast<long long>(model.get(GRB_DoubleAttr_NodeCount));
  if(stat==GRB_OPTIMAL)r.status="OPTIMAL";else if(stat==GRB_INFEASIBLE)r.status="INFEASIBLE";
  else if(stat==GRB_TIME_LIMIT)r.status="TIME_LIMIT";else if(stat==GRB_UNBOUNDED)r.status="UNBOUNDED";
  else if(stat==GRB_INF_OR_UNBD)r.status="INF_OR_UNBD";else r.status="STOPPED_"+std::to_string(stat);
  if(sol>0){r.incumbent=true;r.objective=model.get(GRB_DoubleAttr_ObjVal)+a.obj_constant;r.values.resize(v.size());for(size_t j=0;j<v.size();j++)r.values[j]=v[j].get(GRB_DoubleAttr_X);}
  if(stat!=GRB_INF_OR_UNBD && stat!=GRB_UNBOUNDED && stat!=GRB_INFEASIBLE){double b=model.get(GRB_DoubleAttr_ObjBound);if(std::isfinite(b))r.bound=b+a.obj_constant;}
  if(stat==GRB_OPTIMAL){r.certified=true;r.bound=r.objective;}
  if(r.incumbent&&std::isfinite(r.bound))r.gap=std::max(0.0,(r.objective-r.bound)/std::max(1.0,std::abs(r.objective)));
 }catch(const GRBException&e){r.status="ERROR";r.note=std::to_string(e.getErrorCode())+": "+e.getMessage();}
 catch(const std::exception&e){r.status="ERROR";r.note=e.what();}
 r.runtime=elapsed(clock);return r;
}
}

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <set>
#include <sys/stat.h>
#include <sys/types.h>
using namespace rpm;
namespace {
struct Args {
 std::string instance,objective="both",domain="both",method="all",csv,export_dir,schedule_dir;
 Options opt;
 bool no_solve=false,list=false;
};
void usage(){std::cout<<R"(RIPMSP CPLEX 12.7 / Gurobi 11 research suite (C++14)
Usage: ripmsp_{cplex|gurobi} --instance FILE [--objective tc|mc|both]
  [--domain C|D|both] [--method all|milp|d_milp|c_milp|bd_sum|
   bd_sum_root|hmax|bdmax|matheuristic|dps_mc|dgc_mc|full_feasibility]
  [--seconds 900] [--threads 1] [--seed 20260915] [--tol 1e-6]
  [--csv results.csv] [--schedule-dir DIR] [--export-dir DIR]
  [--no-solve] [--verbose]

Important: a "full_feasibility" feasibility certificate checks whether C* is
attainable with all processing times compressed; it is not an optimization result.
C and D are continuous and discrete compression domains respectively.
)";}
Args parse(int argc,char**argv){Args a;
 for(int i=1;i<argc;i++){
  std::string k=argv[i];
  auto value=[&](){if(i+1>=argc)throw std::runtime_error("missing value for "+k);return std::string(argv[++i]);};
  if(k=="--instance")a.instance=value();else if(k=="--objective")a.objective=value();
  else if(k=="--domain")a.domain=value();else if(k=="--method")a.method=value();
  else if(k=="--seconds")a.opt.seconds=std::stod(value());else if(k=="--threads")a.opt.threads=std::stoi(value());
  else if(k=="--seed")a.opt.seed=std::stoi(value());else if(k=="--tol")a.opt.tol=std::stod(value());
  else if(k=="--csv")a.csv=value();else if(k=="--export-dir")a.export_dir=value();
  else if(k=="--schedule-dir")a.schedule_dir=value();else if(k=="--no-solve")a.no_solve=true;
  else if(k=="--verbose")a.opt.quiet=false;else if(k=="--list")a.list=true;
  else if(k=="--help"||k=="-h"){usage();std::exit(0);}
  else throw std::runtime_error("unknown option: "+k);
 }
 if(!a.list&&a.instance.empty())throw std::runtime_error("--instance is required");
 if(a.objective!="tc"&&a.objective!="mc"&&a.objective!="both")throw std::runtime_error("invalid objective");
 if(a.domain!="C"&&a.domain!="D"&&a.domain!="both")throw std::runtime_error("invalid domain");
 if(a.opt.seconds<=0||a.opt.threads<1||a.opt.tol<=0)throw std::runtime_error("invalid solver parameters");
 return a;
}
std::string base_name(const std::string &p){auto i=p.find_last_of("/\\");return i==std::string::npos?p:p.substr(i+1);}
void make_dirs(const std::string&p){if(p.empty())return;std::string cur;
 for(size_t i=0;i<p.size();i++){
  cur+=p[i];if(p[i]!='/' && i+1!=p.size())continue;
  if(cur=="/")continue;
  if(::mkdir(cur.c_str(),0755)!=0&&errno!=EEXIST)throw std::runtime_error("mkdir "+cur+": "+std::strerror(errno));
 }
}
void parent_dir(const std::string&p){auto i=p.find_last_of('/');if(i!=std::string::npos)make_dirs(p.substr(0,i));}
std::string csvquote(const std::string&s){std::string t="\"";for(char c:s){if(c=='\"')t+='\"';t+=c;}return t+'\"';}
std::vector<std::string> methods(const std::string&kind,const std::string&dom,const std::string&selection){
 if(selection!="all")return {selection};
 if(kind=="tc")return {"milp","d_milp","c_milp","bd_sum"};
 if(dom=="D")return {"milp","d_milp","matheuristic","dps_mc"};
 return {"milp","d_milp","matheuristic","dgc_mc"};
}
bool compatible(const std::string&method,const std::string&kind,const std::string&dom){
 if(method=="full_feasibility")return true;
 if(kind=="tc")return method=="milp"||method=="d_milp"||method=="c_milp"||method=="bd_sum"||method=="bd_sum_root"||method=="bd_no_capacity"||method=="bd_no_initial"||method=="bd_no_symmetry";
 if(method=="milp"||method=="d_milp"||method=="hmax"||method=="bdmax"||method=="matheuristic")return true;
 if(method=="dps_mc")return dom=="D";if(method=="dgc_mc")return dom=="C";return false;
}
Built model_for(const Instance&a,const std::string&method,bool mc,bool disc){
 if(method=="milp")return make_milp(a,mc,disc);
 if(method=="d_milp")return make_d_milp(a,mc,disc);
 if(method=="c_milp"&&!mc)return make_c_milp(a);
 if(method=="bd_sum"||method=="bd_sum_root")return make_bd_master(a,{},false);
 if(method=="full_feasibility"||method=="dps_mc"||method=="dgc_mc")return make_cap(a,*std::max_element(a.d.begin(),a.d.end()));
 throw std::runtime_error("method does not have a standalone LP export");
}
AlgorithmResult run(const Instance&a,const std::string&method,bool mc,bool disc,const Options&opt){
 if(method=="milp"||method=="d_milp"||method=="c_milp")return direct(a,method,mc,disc,opt);
 if(method=="bd_sum")return bd_sum(a,opt,false);if(method=="bd_sum_root")return bd_sum(a,opt,true);
 if(method=="bd_no_capacity")return bd_sum_variant(a,opt,false,true,true,false);
 if(method=="bd_no_initial")return bd_sum_variant(a,opt,true,false,true,false);
 if(method=="bd_no_symmetry")return bd_sum_variant(a,opt,true,true,false,false);
 if(method=="hmax")return hmax(a,opt,disc);if(method=="bdmax")return bdmax(a,opt,disc);
 if(method=="matheuristic")return matheuristic(a,opt,disc);
 if(method=="dps_mc")return dps_mc(a,opt);if(method=="dgc_mc")return dgc_mc(a,opt);
 if(method=="full_feasibility"){
  AlgorithmResult out;Built b=make_cap(a,*std::max_element(a.d.begin(),a.d.end()));out.r=solve(b.model,opt);
  if(out.r.incumbent){out.assignment=get_assignment(a,b.x,out.r);out.r.validated=valid_assignment(a,out.assignment);
   if(!out.r.validated){out.r.certified=false;out.r.status="INVALID_SOLUTION";}
  }
  out.r.note="Full-compression assignment feasibility; only optimal/feasible and infeasible certificates are conclusive";
  return out;
 }
 throw std::runtime_error("unrecognized method: "+method);
}
void schedule_csv(const std::string&dir,const std::string&name,const Instance&a,const AlgorithmResult&res){
 if(dir.empty()||!res.r.validated||res.compression.size()!=size_t(a.n))return;
 make_dirs(dir);std::ofstream f((dir+"/"+name+".csv").c_str());
 f<<"job,machine,p,delta,compression,adjusted_time\n"<<std::setprecision(15);
 for(int j=0;j<a.n;j++)f<<j<<","<<res.assignment[j]<<","<<a.p[j]<<","<<a.d[j]<<","<<res.compression[j]<<","<<a.p[j]-res.compression[j]<<"\n";
}
}
int run_cli(int argc,char**argv){try{
 Args args=parse(argc,argv);if(args.list){usage();return 0;}
 Instance a=read_instance(args.instance);
 if(!args.export_dir.empty())make_dirs(args.export_dir);
 std::ofstream csv;if(!args.csv.empty()){
  parent_dir(args.csv);std::ifstream old(args.csv.c_str());bool header=!old.good()||old.peek()==std::ifstream::traits_type::eof();
  csv.open(args.csv.c_str(),std::ios::app);if(!csv)throw std::runtime_error("cannot write "+args.csv);
  if(header)csv<<"instance,n,m,C,solver,objective_type,domain,method,status,incumbent,certified,validated,objective,bound,gap,runtime_sec,iterations,cuts,nodes,note\n";
 }
 std::cout<<"Solver "<<solver_name()<<" | n="<<a.n<<" m="<<a.m<<" C*="<<a.C<<"\n";
 std::vector<std::string> kinds=args.objective=="both"?std::vector<std::string>{"tc","mc"}:std::vector<std::string>{args.objective};
 std::vector<std::string> doms=args.domain=="both"?std::vector<std::string>{"C","D"}:std::vector<std::string>{args.domain};
 for(const auto&kind:kinds)for(const auto&dom:doms){bool disc=dom=="D";
  if(disc&&!a.integer_data()){std::cerr<<"Discrete compression skipped: input is not integer\n";continue;}
  for(const auto&method:methods(kind,dom,args.method)){
   if(!compatible(method,kind,dom)){if(args.method!="all")throw std::runtime_error("incompatible method");continue;}
   const std::string tag=kind+"_"+dom+"_"+method;
   if(!args.export_dir.empty())try{Built b=model_for(a,method,kind=="mc",disc);const std::string path=args.export_dir+"/"+tag+".lp";
    write_lp(b.model,path);std::cout<<"Exported "<<path<<"\n";}catch(const std::exception&e){std::cout<<"Export not applicable: "<<e.what()<<"\n";}
   if(args.no_solve)continue;
   AlgorithmResult out=run(a,method,kind=="mc",disc,args.opt);const auto&r=out.r;
   std::cout<<tag<<" status="<<r.status<<" obj="<<(r.incumbent?r.objective:std::numeric_limits<double>::quiet_NaN())
            <<" lb="<<(r.bound>-INF/2?r.bound:std::numeric_limits<double>::quiet_NaN())
            <<" t="<<r.runtime<<" certified="<<r.certified<<" validated="<<r.validated<<"\n";
   schedule_csv(args.schedule_dir,tag,a,out);
   if(csv){csv<<csvquote(base_name(args.instance))<<","<<a.n<<","<<a.m<<","<<a.C<<","<<solver_name()<<","<<kind<<","<<dom<<","<<method<<","<<r.status<<","<<r.incumbent<<","<<r.certified<<","<<r.validated<<",";
    if(r.incumbent)csv<<std::setprecision(15)<<r.objective;csv<<",";if(r.bound>-INF/2)csv<<r.bound;csv<<",";
    if(r.incumbent&&r.bound>-INF/2)csv<<r.gap;csv<<","<<r.runtime<<","<<r.iterations<<","<<r.cuts<<","<<r.nodes<<","<<csvquote(r.note)<<"\n";csv.flush();}
  }
 }
 return 0;
}catch(const std::exception&e){std::cerr<<"Error: "<<e.what()<<"\n";usage();return 2;}}


// -----------------------------------------------------------------------------
// SELF-CONTAINED ONE-CLICK DEMO.  No input file or command line is needed.
// To run the full benchmark later, pass --instance FILE --objective ... as
// command-line arguments using Xcode Scheme > Run > Arguments.
// -----------------------------------------------------------------------------
#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>

static int run_builtin_demo() {
 using namespace rpm;
 std::cout << "\n=========================================================\n"
           << " RIPMSP: TC and MC; " << solver_name() << " one-click test\n"
           << " MILP, D-MILP, C-MILP, BD_sum, BD_sum-Root,\n"
           << " H_max, BD_max, Matheuristic, DPS-MC, DGC-MC\n"
           << "=========================================================\n";
 Options opt; opt.seconds=12; opt.threads=1; opt.seed=20260915;
 opt.tol=1e-6; opt.max_iterations=300; opt.quiet=true;
 struct TestCase {std::string name; Instance data; std::string kind; bool disc; double expected;};
 std::vector<TestCase> tests={
   {"tc_gap_continuous",{3,2,10,{8,8,8},{3,3,3}},"tc",false,6.0},
   {"tc_gap_discrete",  {3,2,10,{8,8,8},{3,3,3}},"tc",true,6.0},
   {"mc_half_continuous",{2,1,5,{3,3},{2,2}},"mc",false,0.5},
   {"mc_half_discrete",  {2,1,5,{3,3},{2,2}},"mc",true,1.0},
   {"tc_lp_example",  {2,2,8,{10,10},{5,5}},"tc",false,4.0},
   {"mc_two_machines",{2,2,8,{10,10},{5,5}},"mc",false,2.0}
 };
 const std::string csv_name="RIPMSP_demo_"+solver_name()+".csv";
 std::ofstream csv(csv_name.c_str());
 if(csv) csv << "test,solver,objective,domain,method,status,objective_value,expected,lower_bound,gap,certified,validated,seconds,verdict\n";
 int checked=0,failed=0,inconclusive=0;
 for(const auto&test:tests){
   test.data.check();
   const std::string dom=test.disc?"D":"C";
   auto names=methods(test.kind,dom,"all");
   std::cout << "\n" << test.name << " | expected=" << test.expected << "\n";
   for(const auto&method:names) {
     const auto r=run(test.data,method,test.kind=="mc",test.disc,opt).r;
     bool precise=r.incumbent&&r.validated&&std::abs(r.objective-test.expected)<1e-4;
     bool exact=(method=="milp"||method=="d_milp"||method=="c_milp"||
                 method=="bd_sum"||method=="bd_sum_root"||method=="dps_mc"||method=="dgc_mc");
     std::string verdict;
     // Exact methods must certify the expected optimum. Heuristics only need
     // a validated feasible incumbent; a suboptimal heuristic is not a bug.
     if(!exact) {
       if(r.incumbent && r.validated && r.objective + 1e-4 >= test.expected)
         verdict="PASS_FEASIBLE";
       else if(r.incumbent && r.validated && r.objective < test.expected-1e-4)
         verdict="FAIL";
       else verdict="INCONCLUSIVE";
     } else if(precise && r.certified)verdict="PASS";
     else if(r.incumbent && r.validated && r.certified && !precise)verdict="FAIL";
     else if(r.incumbent && r.validated && r.objective < test.expected-1e-4)verdict="FAIL";
     else verdict="INCONCLUSIVE";
     ++checked;
     if(verdict=="FAIL")++failed;
     if(verdict=="INCONCLUSIVE")++inconclusive;
     std::cout << "  " << std::setw(15) << std::left << method
               << " " << std::setw(14) << std::left << verdict
               << " obj=" << (r.incumbent?std::to_string(r.objective):"N/A")
               << " status=" << r.status << " validated=" << r.validated
               << " proof=" << r.certified << "\n";
     if(csv) {
       csv << test.name << ',' << solver_name() << ',' << test.kind << ',' << dom << ','
           << method << ',' << r.status << ',';
       if(r.incumbent)csv<<std::setprecision(16)<<r.objective;
       csv<<','<<test.expected<<',';
       if(std::isfinite(r.bound)&&r.bound>-INF/2)csv<<r.bound;
       csv<<',';
       if(std::isfinite(r.gap)&&r.gap<INF/2)csv<<r.gap;
       csv<<','<<r.certified<<','<<r.validated<<','<<r.runtime<<','<<verdict<<'\n';
     }
   }
 }
 // LP relaxation comparison: specifically the original R1 MILP linearization.
 {
  Instance g{2,2,8,{10,10},{5,5}};
  const auto original=make_milp(g,false,false,true);
  const auto disagg=make_d_milp(g,false,false,true);
  const auto a=solve(original.model,opt);
  const auto b=solve(disagg.model,opt);
  bool ok=a.certified&&b.certified&&
       std::abs(a.objective-2.0)<1e-4&&std::abs(b.objective-4.0)<1e-4;
  std::cout<<"\nLP-relaxation test: MILP="<<(a.incumbent?a.objective:-1)
           <<" / D-MILP="<<(b.incumbent?b.objective:-1)
           <<"  "<<(ok?"PASS":"INCONCLUSIVE/FAIL")<<"\n";
  checked++;if(!ok)inconclusive++;
 }
 // Prove infeasibility of a full-compression instance.
 {
  Instance g{3,2,10,{9,9,9},{1,1,1}};
  const auto b=make_cap(g,1.0);
  const auto r=solve(b.model,opt);
  bool ok=r.status=="INFEASIBLE";
  std::cout<<"Full-compression infeasibility test: " <<r.status
           <<"  "<<(ok?"PASS":"INCONCLUSIVE/FAIL")<<"\n";
  checked++;if(!ok)inconclusive++;
 }
 std::cout<<"\nChecked="<<checked<<"  Failed="<<failed
          <<"  Inconclusive="<<inconclusive<<"\n";
 std::cout<<"CSV output: "<<csv_name<<" (Xcode working directory)\n";
 std::cout<<"For custom/frozen instance tests set Xcode Scheme arguments, e.g.\n"
          <<"--instance /absolute/path/to/tc_gap.txt --objective both --domain both "
          <<"--method all --seconds 60 --csv /absolute/path/to/results.csv\n";
 // Heuristic / exact runs can time out; failure to prove is not a false optimum.
 return failed ? 2 : (inconclusive ? 1 : 0);
}
// -----------------------------------------------------------------------------
// R1 BATCH EXPERIMENT ADDON (C++14)
// Single source file; use in either the Gurobi-11 or CPLEX-Concert backend.
// When run with no Xcode Scheme arguments, this executes the PILOT batch.
// Input files are frozen on first creation and reused in both solver projects.
// -----------------------------------------------------------------------------
#include <random>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <ctime>

namespace batch {
using rpm::Instance;
using rpm::Options;
using rpm::AlgorithmResult;

struct Meta {
  std::string id, pt_class;
  int n=0,m=0,replicate=0,seed=0,raw_C=0,used_C=0,necessary_C=0;
  bool adjusted=false;
  double rho=1.0,actual_rho=1.0;
  long long total_p=0,total_d=0,total_min=0;
};
struct Sample {Meta meta;Instance data;};
struct Config {
  bool full=false,generate_only=false,screen_only=false,force=false,ablation=false;
  int replicates=10,threads=1,seed=20260915,only_n=0,only_m=0;
  double seconds=900.0,tol=1e-6;
  std::string out,objective="both",domain="both",method="all",only_pt="";double only_rho=0;
};

static std::string home_desktop(){
  const char *env=std::getenv("RIPMSP_OUTPUT_DIR");
  if(env && *env)return std::string(env);
  const char *home=std::getenv("HOME");
  if(!home || !*home)throw std::runtime_error("Cannot locate HOME; use --out /absolute/path");
  return std::string(home)+"/Desktop/RIPMSP_R1_Experiments";
}
static std::string fmt(double x,int precision=2){std::ostringstream s;s<<std::fixed<<std::setprecision(precision)<<x;return s.str();}
static std::string rho_tag(double x){int v=int(std::llround(x*100));return std::to_string(v);}
static bool exists(const std::string &p){std::ifstream in(p.c_str());return in.good();}
static void strict_open(std::ofstream &file,const std::string &path){
  file.open(path.c_str());
  if(!file)throw std::runtime_error("Cannot create "+path+" (Desktop permission / path?)");
}
static std::string basename(std::string p){size_t n=p.find_last_of('/');return n==std::string::npos?p:p.substr(n+1);}
static std::string make_id(const std::string &pt,int n,int m,double rho,int run){
  return pt+"_rho"+rho_tag(rho)+"_n"+std::to_string(n)+"_m"+std::to_string(m)+"_r"+std::to_string(run);
}
static unsigned int archived_seed(int n,int m,const std::string &pt,double rho,int rep){
  int pt_code=(pt=="PT-W")?2:1;
  int rho_code=int(std::llround(rho*100.0));
  return 20260429u+1000003u*unsigned(rep)+10007u*unsigned(n)+1009u*unsigned(m)
       +101u*unsigned(pt_code)+17u*unsigned(rho_code);
}
static Sample generate(int n,int m,const std::string&pt,double rho,int rep){
  if(n<1||m<1||m>n||rep<1)throw std::runtime_error("bad generator parameters");
  if(pt!="PT-N"&&pt!="PT-W")throw std::runtime_error("unknown processing class");
  Sample s;Meta &t=s.meta;Instance &a=s.data;
  a.n=t.n=n;a.m=t.m=m;t.pt_class=pt;t.rho=rho;t.replicate=rep;
  t.id=make_id(pt,n,m,rho,rep);const unsigned int seed=archived_seed(n,m,pt,rho,rep);
  t.seed=int(seed);
  std::mt19937 rng(seed);a.p.resize(n);a.d.resize(n);
  if(pt=="PT-N"){
    std::uniform_int_distribution<int> P(10,24),D(1,5);
    for(int j=0;j<n;++j){int p=P(rng);int d=D(rng);a.p[j]=p;a.d[j]=std::min(d,p-1);}
  }else{
    std::uniform_int_distribution<int> P(1,100);
    std::uniform_real_distribution<double> R(0.10,0.30);
    for(int j=0;j<n;++j){int p=P(rng);a.p[j]=p;
      if(p<=1)a.d[j]=0;
      else {double r=R(rng);a.d[j]=std::min(p-1,int(std::ceil(r*double(p))));}
    }
  }
  int largest_min=0;
  for(int j=0;j<n;++j){t.total_p+=std::llround(a.p[j]);t.total_d+=std::llround(a.d[j]);
    int min_p=int(std::llround(a.p[j]-a.d[j]));t.total_min+=min_p;largest_min=std::max(largest_min,min_p);}
  t.raw_C=int(std::ceil(double(t.total_p)/(double(m)*rho)));
  // This is only a necessary load-bound adjustment, NOT a feasibility certificate.
  t.necessary_C=std::max(largest_min,int((t.total_min+m-1)/m));
  t.used_C=std::max(t.raw_C,t.necessary_C);
  t.adjusted=t.used_C!=t.raw_C;
  a.C=t.used_C;
  t.actual_rho=double(t.total_p)/(double(m)*a.C);
  a.check();return s;
}
static std::vector<std::pair<int,int>> full_pairs(){
  return {{20,2},{20,3},{20,5},{30,2},{30,3},{30,5},{30,10},
          {50,2},{50,3},{50,5},{50,10},
          {100,2},{100,3},{100,5},{100,10},
          {200,2},{200,3},{200,5},{200,10}};
}
static std::vector<std::pair<int,int>> pilot_pairs(){
  // Edit these two pairs if you want to test different n,m from Xcode Cmd+R.
  return {{20,2},{30,3}};
}
static std::vector<Sample> all_samples(int repetitions){
  std::vector<Sample> all;
  for(const std::string &pt:std::vector<std::string>{"PT-N","PT-W"})
    for(double rho:std::vector<double>{1.05,1.25})
      for(const auto &nm:full_pairs())
        for(int r=1;r<=repetitions;++r)all.push_back(generate(nm.first,nm.second,pt,rho,r));
  return all;
}
static std::string raw_path(const std::string &root,const Meta &t){
  return root+"/instances/"+t.id+".txt";
}
static void save_raw_once(const std::string &root,const Sample &s){
  const std::string path=raw_path(root,s.meta);
  if(exists(path)){
    // The very same file must be used across both solvers and every run.
    const Instance old=rpm::read_instance(path);
    if(old.n!=s.data.n||old.m!=s.data.m||std::abs(old.C-s.data.C)>1e-9 ||
       old.p!=s.data.p||old.d!=s.data.d)
      throw std::runtime_error("FROZEN INSTANCE MISMATCH: "+path+
        " . Stop; do not overwrite archived inputs. Use another --out folder if intentionally changing design.");
    return;
  }
  std::ofstream f;strict_open(f,path);
  f<<"# RIPMSP R1 frozen input; job order is fixed; data are solver independent\n";
  f<<"# id="<<s.meta.id<<" class="<<s.meta.pt_class<<" seed="<<s.meta.seed
   <<" rho="<<fmt(s.meta.rho)<<" raw_C="<<s.meta.raw_C
   <<" adjusted="<<int(s.meta.adjusted)<<" actual_rho="<<fmt(s.meta.actual_rho,9)<<"\n";
  f<<s.data.n<<" "<<s.data.m<<" "<<int(s.data.C)<<"\n";
  for(int j=0;j<s.data.n;j++)f<<int(s.data.p[j])<<" "<<int(s.data.d[j])<<"\n";
  if(!f)throw std::runtime_error("Write error: "+path);
}
static void save_archive(const std::string &root,const std::vector<Sample>&all){
  make_dirs(root+"/instances");make_dirs(root+"/results");make_dirs(root+"/schedules");make_dirs(root+"/witnesses");
  const std::string manifest=root+"/instance_manifest.csv";
  const std::string rawcsv=root+"/raw_jobs.csv";
  bool manifest_new=!exists(manifest), raw_new=!exists(rawcsv);
  if(!manifest_new){std::ifstream old(manifest.c_str());std::string row;size_t count=0;
    while(std::getline(old,row))++count;
    if(count!=all.size()+1)throw std::runtime_error("Frozen manifest length differs; keep ten replicates or use NEW --out path");}
  if(!raw_new){std::ifstream old(rawcsv.c_str());std::string row;size_t count=0,want=1;
    for(const auto&sample:all)want+=size_t(sample.data.n);
    while(std::getline(old,row))++count;
    if(count!=want)throw std::runtime_error("Frozen raw_jobs length differs; use NEW --out path");}
  std::ofstream mfile,jfile;
  if(manifest_new){strict_open(mfile,manifest);
    mfile<<"instance_id,pt_class,n,m,replicate,seed,rho_nominal,rho_actual,C_raw,C_used,C_adjusted,necessary_C,sum_p,sum_delta,sum_min_p,file\n";}
  if(raw_new){strict_open(jfile,rawcsv);
    jfile<<"instance_id,job,p,delta,min_processing_time\n";}
  for(const auto&s:all){save_raw_once(root,s);const Meta&t=s.meta;
    if(manifest_new)mfile<<t.id<<","<<t.pt_class<<","<<t.n<<","<<t.m<<","<<t.replicate<<","<<t.seed<<","
      <<fmt(t.rho,6)<<","<<fmt(t.actual_rho,9)<<","<<t.raw_C<<","<<t.used_C<<","<<int(t.adjusted)<<","
      <<t.necessary_C<<","<<t.total_p<<","<<t.total_d<<","<<t.total_min<<","
      <<"instances/"<<t.id<<".txt\n";
    if(raw_new)for(int j=0;j<s.data.n;j++)jfile<<t.id<<","<<j<<","<<int(s.data.p[j])<<","<<int(s.data.d[j])
      <<","<<int(s.data.p[j]-s.data.d[j])<<"\n";
  }
  if(manifest_new&&!mfile)throw std::runtime_error("Could not finish manifest");
  if(raw_new&&!jfile)throw std::runtime_error("Could not finish raw data CSV");
}
static std::vector<Sample> selected(const std::vector<Sample>&all,const Config&opt){
 const bool targeted=opt.only_n>0||opt.only_m>0||!opt.only_pt.empty()||opt.only_rho>0;
 const auto ps=pilot_pairs();std::vector<Sample> out;
 for(const auto&s:all){
   if(!opt.full&&!targeted){
     if(s.meta.pt_class!="PT-N"||std::abs(s.meta.rho-1.05)>1e-8)continue;
     if(std::find(ps.begin(),ps.end(),std::make_pair(s.meta.n,s.meta.m))==ps.end())continue;
   }
   if(opt.only_n>0&&s.meta.n!=opt.only_n)continue;
   if(opt.only_m>0&&s.meta.m!=opt.only_m)continue;
   if(!opt.only_pt.empty()&&s.meta.pt_class!=opt.only_pt)continue;
   if(opt.only_rho>0&&std::abs(s.meta.rho-opt.only_rho)>1e-8)continue;
   out.push_back(s);
 }
 return out;
}
static bool certified_feasible(const AlgorithmResult&r){
  // Validated assignment is a constructive feasibility witness even if solver stopped early.
  return r.r.incumbent && r.r.validated && !r.assignment.empty();
}
static std::string kind_name(const std::string&k){return k=="C"?"continuous":"discrete";}
static void write_result_header(std::ofstream &f){
  f<<"instance_id,pt_class,n,m,replicate,seed,rho_nominal,rho_actual,C_raw,C_used,C_adjusted,solver,objective,domain,method,"
   <<"status,incumbent,certified,validated,objective_value,best_bound,relative_gap,runtime_sec,iterations,cuts,nodes,note,"
   <<"gap_percent,absolute_gap,solver_time_limit_sec,threads,tc_capacity_lower_bound,total_compression,"
   <<"max_job_compression,compressed_jobs,compression_ratio,bd_init_sec,bd_root_sec,bd_master_sec,"
   <<"bd_root_solves,bd_integer_solves,bd_root_cuts,bd_integer_cuts,cpu_sec,over_time_limit\n";
}
static void write_result(std::ofstream&f,const Sample &s,const std::string&kind,const std::string&dom,
                          const std::string&method,const AlgorithmResult &res,const Config&config){
  const auto&t=s.meta;const auto&r=res.r;
  f<<t.id<<","<<t.pt_class<<","<<t.n<<","<<t.m<<","<<t.replicate<<","<<t.seed<<","
   <<fmt(t.rho,6)<<","<<fmt(t.actual_rho,9)<<","<<t.raw_C<<","<<t.used_C<<","<<int(t.adjusted)
   <<","<<solver_name()<<","<<kind<<","<<kind_name(dom)<<","<<method<<","<<r.status<<","<<int(r.incumbent)
   <<","<<int(r.certified)<<","<<int(r.validated)<<",";
  if(r.incumbent)f<<std::setprecision(15)<<r.objective;
  f<<",";
  if(r.bound>-rpm::INF/2&&std::isfinite(r.bound))f<<r.bound;
  f<<",";
  if(r.incumbent&&r.bound>-rpm::INF/2&&std::isfinite(r.gap))f<<r.gap;
  f<<","<<r.runtime<<","<<r.iterations<<","<<r.cuts<<","<<r.nodes<<","<<csvquote(r.note);
  const double cap_lb=std::max(0.0,double(t.total_p)-double(t.m)*double(t.used_C));
  double total_comp=0,max_comp=0;int changed=0;
  if(r.validated && res.compression.size()==size_t(s.data.n)){
    for(double c:res.compression){total_comp+=c;max_comp=std::max(max_comp,c);if(c>1e-7)++changed;}
  }
  f<<",";
  if(r.incumbent && std::isfinite(r.gap)&&r.gap<rpm::INF/2)f<<std::setprecision(15)<<100.0*r.gap;
  f<<",";
  if(r.incumbent&&r.bound>-rpm::INF/2&&std::isfinite(r.bound))
     f<<std::setprecision(15)<<std::max(0.0,r.objective-r.bound);
  f<<","<<config.seconds<<","<<config.threads<<","<<cap_lb<<",";
  if(r.validated&&res.compression.size()==size_t(s.data.n))
    f<<total_comp<<","<<max_comp<<","<<changed<<","<<(t.total_p?total_comp/double(t.total_p):0.0);
  else f<<",,,";
  f<<","<<r.bd_init_sec<<","<<r.bd_root_sec<<","<<r.bd_master_sec
   <<","<<r.bd_root_solves<<","<<r.bd_integer_solves<<","<<r.bd_root_cuts
   <<","<<r.bd_integer_cuts<<","<<r.cpu_sec<<","<<int(r.runtime>config.seconds+0.05)<<"\n";
  f.flush();
}
static void save_screen(std::ofstream &f,const Sample&s,const AlgorithmResult&r){
  const std::string label=certified_feasible(r)?"FEASIBLE":
    (r.r.certified&&r.r.status=="INFEASIBLE"?"INFEASIBLE":"UNKNOWN");
  f<<s.meta.id<<","<<solver_name()<<","<<label<<","<<r.r.status<<","<<int(r.r.validated)
   <<","<<int(r.r.certified)<<","<<r.r.runtime<<","<<csvquote(r.r.note)<<"\n";f.flush();
}
static std::set<std::string> existing_keys(const std::string &file){
  std::set<std::string> keys;std::ifstream f(file.c_str());std::string row;
  std::getline(f,row); // CSV header
  while(std::getline(f,row)){
    // Keys only use plain no-comma metadata fields (index 0,12,13,14).
    std::vector<std::string> col;std::istringstream ss(row);std::string v;
    for(int i=0;i<15 && std::getline(ss,v,',');++i)col.push_back(v);
    if(col.size()==15)keys.insert(col[0]+"|"+col[12]+"|"+col[13]+"|"+col[14]);
  }
  return keys;
}
static bool has_screened_feasible(const std::string &screenfile,const std::string &id){
  std::ifstream f(screenfile.c_str());std::string row;
  while(std::getline(f,row)){
    // A previous *validated* feasible assignment is safe to reuse even after timeout.
    if(row.compare(0,id.size()+1,id+",")==0 && row.find(",FEASIBLE,")!=std::string::npos)return true;
  }
  return false;
}
static void document_settings(const std::string &root,const Config &c,const std::string &profile){
  std::ofstream f;strict_open(f,root+"/results/settings_"+solver_name()+"_"+profile+".txt");
  f<<"RIPMSP R1 paired benchmark | solver="<<solver_name()<<"\n";
  f<<"profile="<<profile<<"; 19 pairs x 2 classes x 2 rho x 10 replicates=760 frozen inputs (full default)\n";
  f<<"nominal rho 1.05 / 1.25; target adjusted by NECESSARY load LB only; NOT feasibility proof\n";
  f<<"time_limit_sec="<<c.seconds<<"; threads="<<c.threads<<"; seed="<<c.seed<<"; relative_gap_tol="<<c.tol<<"\n";
  f<<"method=all, both objectives and both domains unless arguments restrict\n";
  f<<"Feasibility is screened with exact full-compression assignment model before optimization\n";
  f<<"Unproven infeasibility and timeouts are UNKNOWN, not INFEASIBLE\n";
  f<<"Results are append-and-resume; --force overwrites profile result/screening CSVs only\n";
  f<<"Shared witness files allow either solver to use a feasible assignment found by the other\n";
  f<<"Total wall time measured around each method call including construction and recovery\n";
  f<<"CPU seconds from std::clock: PROCESS CPU use; not solver-reported CPU time\n";
  f<<"BD ablation is separate: capacity bound, initialization, symmetry, LP-root cuts\n";
  f<<"Original job data and target C are not modified in response to solve results\n";
}
static Config parse(int argc,char**argv){
  Config b;b.out=home_desktop();
  bool changed_seconds=false;
  for(int i=1;i<argc;++i){std::string flag=argv[i];
    auto val=[&](){if(i+1>=argc)throw std::runtime_error("Missing value for "+flag);return std::string(argv[++i]);};
    if(flag=="--batch"||flag=="--pilot")b.full=false;
    else if(flag=="--bd-ablation")b.ablation=true;
    else if(flag=="--full")b.full=true;
    else if(flag=="--generate-only")b.generate_only=true;
    else if(flag=="--screen-only")b.screen_only=true;
    else if(flag=="--force")b.force=true;
    else if(flag=="--out")b.out=val();
    else if(flag=="--seconds"){b.seconds=std::stod(val());changed_seconds=true;}
    else if(flag=="--threads")b.threads=std::stoi(val());
    else if(flag=="--seed")b.seed=std::stoi(val());
    else if(flag=="--tol")b.tol=std::stod(val());
    else if(flag=="--replicates")b.replicates=std::stoi(val());
    else if(flag=="--n")b.only_n=std::stoi(val());
    else if(flag=="--m")b.only_m=std::stoi(val());
    else if(flag=="--pt")b.only_pt=val();
    else if(flag=="--rho")b.only_rho=std::stod(val());
    else if(flag=="--objective")b.objective=val();
    else if(flag=="--domain")b.domain=val();
    else if(flag=="--method")b.method=val();
    else throw std::runtime_error("Unknown batch option: "+flag);
  }
  if(b.full&&!changed_seconds)b.seconds=900;
  if(b.ablation){b.objective="tc";b.domain="C";b.method="all";}
  if(b.replicates!=10)throw std::runtime_error("R1 frozen benchmark requires --replicates 10; use filters --n/--m/--pt/--rho to select subsets");
  if(b.only_n<0||b.only_m<0||(b.only_pt!=""&&b.only_pt!="PT-N"&&b.only_pt!="PT-W")||
     (b.only_rho!=0&&std::abs(b.only_rho-1.05)>1e-8&&std::abs(b.only_rho-1.25)>1e-8))
       throw std::runtime_error("Invalid --n/--m/--pt/--rho filter");
  if(b.seconds<=0||b.threads<1||b.replicates<1||b.replicates>100||b.tol<=0)
    throw std::runtime_error("Invalid batch parameter (seconds/threads/replicates/tol)");
  if(b.objective!="tc"&&b.objective!="mc"&&b.objective!="both")throw std::runtime_error("Invalid objective");
  if(b.domain!="C"&&b.domain!="D"&&b.domain!="both")throw std::runtime_error("Invalid domain");
  if(b.out.empty()||b.out[0]!='/')throw std::runtime_error("--out must be an absolute folder path");
  return b;
}
static std::string profile_name(const Config&c){
  std::string s=std::string(c.ablation?"bd_ablation_":"")+(c.full?"full":"pilot")+
    "_"+std::to_string(c.replicates)+"rep_"+fmt(c.seconds,2)+"sec_th"+
    std::to_string(c.threads)+"_seed"+std::to_string(c.seed)+"_tol"+fmt(c.tol,8);
  if(c.only_n>0)s+="_n"+std::to_string(c.only_n);
  if(c.only_m>0)s+="_m"+std::to_string(c.only_m);
  if(!c.only_pt.empty())s+="_"+c.only_pt;
  if(c.only_rho>0)s+="_rho"+rho_tag(c.only_rho);
  return s;
}
static std::string witness_file(const std::string &root,const std::string &id){
  return root+"/witnesses/"+id+".txt";
}
static bool read_shared_witness(const std::string&root,const Sample&s){
  const std::string path=witness_file(root,s.meta.id);
  if(!exists(path))return false;
  std::ifstream f(path.c_str());int n,m,C;
  if(!(f>>n>>m>>C)||n!=s.data.n||m!=s.data.m||C!=int(s.data.C))
    throw std::runtime_error("Witness metadata mismatch: "+path);
  std::vector<int> as;
  for(int j=0;j<n;++j){int machine;if(!(f>>machine))throw std::runtime_error("Invalid witness file: "+path);as.push_back(machine);}
  if(!rpm::valid_assignment(s.data,as))throw std::runtime_error("Witness fails independent feasibility check: "+path);
  return true;
}
static void save_shared_witness(const std::string&root,const Sample&s,const AlgorithmResult&r){
  if(!certified_feasible(r))return;
  const std::string path=witness_file(root,s.meta.id);
  if(exists(path)){if(!read_shared_witness(root,s))throw std::runtime_error("witness not found after exists");return;}
  std::ofstream f;strict_open(f,path);
  f<<s.data.n<<" "<<s.data.m<<" "<<int(s.data.C)<<"\n";
  for(int machine:r.assignment)f<<machine<<"\n";
  if(!f)throw std::runtime_error("Failed to write witness "+path);
}
struct Stats {
  int total=0,certified=0,validated=0,with_obj=0,with_gap=0,incumbent=0;
  double obj_sum=0,gap_sum=0,time_sum=0,node_sum=0;
  std::vector<double> times,cert_times;
};
static double median(std::vector<double> v){
 if(v.empty())return 0;
 std::sort(v.begin(),v.end());size_t n=v.size();
 return n%2?v[n/2]:(v[n/2-1]+v[n/2])/2.0;
}
static void summarize(const std::string&results,const std::string&summary){
  std::map<std::string,Stats> groups;
  std::ifstream f(results.c_str());std::string line;std::getline(f,line);
  while(std::getline(f,line)){
    std::vector<std::string> col;std::istringstream ss(line);std::string token;
    for(int j=0;j<26 && std::getline(ss,token,',');++j)col.push_back(token);
    if(col.size()<26)continue;
    const std::string key=col[1]+"|"+col[2]+"|"+col[3]+"|"+col[6]+"|"+col[12]+"|"+col[13]+"|"+col[14];
    Stats &st=groups[key];st.total++;
    st.certified+=col[17]=="1";st.validated+=col[18]=="1";st.incumbent+=col[16]=="1";
    try{
      if(col[18]=="1"&&!col[19].empty()){st.with_obj++;st.obj_sum+=std::stod(col[19]);}
      if(!col[21].empty()){st.with_gap++;st.gap_sum+=std::stod(col[21]);}
      const double runtime=std::stod(col[22]);
      st.time_sum+=runtime;st.times.push_back(runtime);
      if(col[17]=="1"&&col[18]=="1")st.cert_times.push_back(runtime);
      if(!col[25].empty())st.node_sum+=std::stod(col[25]);
    }catch(const std::exception&){/* Never treat a missing number as a result. */}
  }
  std::ofstream out;strict_open(out,summary);
  out<<"pt_class,n,m,rho_nominal,objective,domain,method,n_runs,n_certified,n_validated,"
     <<"mean_validated_objective,mean_gap_fraction,mean_seconds,mean_nodes,"
     <<"n_incumbent,certified_rate,mean_gap_percent,median_seconds,median_certified_seconds\n";
  for(const auto&kv:groups){std::string token;std::istringstream ss(kv.first);std::vector<std::string> v;
    while(std::getline(ss,token,'|'))v.push_back(token);
    if(v.size()!=7)continue;const auto &s=kv.second;
    for(size_t k=0;k<v.size();++k)out<<(k?",":"")<<v[k];
    out<<","<<s.total<<","<<s.certified<<","<<s.validated<<",";
    if(s.with_obj)out<<s.obj_sum/s.with_obj;
    out<<",";if(s.with_gap)out<<s.gap_sum/s.with_gap;
    out<<","<<(s.total?s.time_sum/s.total:0)<<","<<(s.total?s.node_sum/s.total:0)
       <<","<<s.incumbent<<","<<(s.total?double(s.certified)/s.total:0)<<",";
    if(s.with_gap)out<<100.0*s.gap_sum/s.with_gap;
    out<<","<<median(s.times)<<",";
    if(!s.cert_times.empty())out<<median(s.cert_times);
    out<<"\n";
  }
}
static bool method_is_exact(const std::string&s){
  return s=="milp"||s=="d_milp"||s=="c_milp"||s=="bd_sum"||s=="bd_sum_root"||s=="bd_no_capacity"||s=="bd_no_initial"||s=="bd_no_symmetry"||s=="dps_mc"||s=="dgc_mc";
}
static bool approx(double a,double b){return std::abs(a-b)<=1e-5*std::max(1.0,std::max(std::abs(a),std::abs(b)));}
static void warn(std::ofstream&f,const std::string&id,const std::string&kind,const std::string&dom,
                 const std::string&method,const std::string&msg){
  f<<id<<","<<solver_name()<<","<<kind<<","<<dom<<","<<method<<","<<csvquote(msg)<<"\n";f.flush();
}
int run(int argc,char **argv){
 try{
  const Config config=parse(argc,argv);
  const std::string root=config.out;
  make_dirs(root);
  const auto all=all_samples(config.replicates);
  std::cout<<"\nRIPMSP R1 | frozen paired experiments | "<<solver_name()<<"\n";
  std::cout<<"Shared data folder: "<<root<<"\n";
  std::cout<<"Generating/verifying "<<all.size()<<" archived input files..."<<std::endl;
  save_archive(root,all);
  std::cout<<"Original data: "<<root<<"/instances/ , instance_manifest.csv, raw_jobs.csv\n";
  if(config.generate_only){std::cout<<"--generate-only: saved raw data, no optimization\n";return 0;}
  const std::string profile=profile_name(config);
  document_settings(root,config,profile);
  const auto jobs=selected(all,config);
  const std::string resultpath=root+"/results/results_"+solver_name()+"_"+profile+".csv";
  const std::string screenpath=root+"/results/screening_"+solver_name()+"_"+profile+".csv";
  const std::string warnpath=root+"/results/warnings_"+solver_name()+"_"+profile+".csv";
  const std::string summarypath=root+"/results/summary_"+solver_name()+"_"+profile+".csv";
  const std::string progresspath=root+"/results/progress_"+solver_name()+"_"+profile+".log";
  const bool result_new=!exists(resultpath)||config.force;
  const bool screen_new=!exists(screenpath)||config.force;
  const bool warn_new=!exists(warnpath)||config.force;
  std::set<std::string> done=config.force?std::set<std::string>{}:existing_keys(resultpath);
  std::ofstream rf,sf,wf,progress;
  progress.open(progresspath.c_str(),config.force?std::ios::trunc:std::ios::app);
  rf.open(resultpath.c_str(),config.force?std::ios::trunc:std::ios::app);
  sf.open(screenpath.c_str(),config.force?std::ios::trunc:std::ios::app);
  wf.open(warnpath.c_str(),config.force?std::ios::trunc:std::ios::app);
  if(!rf||!sf||!wf||!progress)throw std::runtime_error("Cannot open output CSV/log files in "+root+"/results");
  if(result_new)write_result_header(rf);
  if(screen_new)sf<<"instance_id,solver,screening,status,validated,certified,seconds,note\n";
  if(warn_new)wf<<"instance_id,solver,objective,domain,method,warning\n";
  Options opt;opt.seconds=config.seconds;opt.threads=config.threads;opt.seed=config.seed;
  opt.tol=config.tol;opt.quiet=true;
  int fea=0,infea=0,unknown=0,methods_run=0,skipped=0;
  std::cout<<"Profile "<<profile<<": testing "<<jobs.size()<<" inputs; "
           <<"time limit "<<config.seconds<<" seconds/method; threads "<<config.threads<<"\n";
  for(size_t pos=0;pos<jobs.size();++pos){
    const auto&s=jobs[pos];const auto &a=s.data;
    std::cout<<"["<<(pos+1)<<"/"<<jobs.size()<<"] "<<s.meta.id<<" "<<std::flush;
    bool feasible=false,infeasible=false;
    // The output files are frozen before screening; never change C* if infeasible.
    if(read_shared_witness(root,s)){feasible=true;
      if(!has_screened_feasible(screenpath,s.meta.id)){
        sf<<s.meta.id<<","<<solver_name()<<",FEASIBLE,SHARED_WITNESS,1,0,0,"<<csvquote("validated shared assignment")<<"\n";
        sf.flush();
      }
      std::cout<<"screen=SHARED_WITNESS";
    }else if(has_screened_feasible(screenpath,s.meta.id) && !config.force){feasible=true;
      std::cout<<"screen=CACHED_FEASIBLE";
    }else{
      const auto clock0=std::chrono::steady_clock::now();
      AlgorithmResult scr=::run(a,"full_feasibility",false,false,opt);
      scr.r.runtime=rpm::elapsed(clock0);
      save_shared_witness(root,s,scr);
      feasible=certified_feasible(scr);
      infeasible=(scr.r.status=="INFEASIBLE"&&scr.r.certified);
      save_screen(sf,s,scr);
      std::cout<<"screen="<<(feasible?"FEASIBLE":infeasible?"INFEASIBLE":"UNKNOWN");
    }
    if(feasible)++fea;else if(infeasible)++infea;else ++unknown;
    if(!feasible){std::cout<<" (skip optimization)\n";continue;}
    if(config.screen_only){std::cout<<" (screen only)\n";continue;}
    const auto kinds=config.objective=="both"?std::vector<std::string>{"tc","mc"}:std::vector<std::string>{config.objective};
    const auto doms=config.domain=="both"?std::vector<std::string>{"C","D"}:std::vector<std::string>{config.domain};
    for(const auto&kind:kinds)for(const auto&dom:doms){
      std::vector<std::pair<std::string,double>> certified;
      const auto method_list=config.ablation ?
        std::vector<std::string>{"bd_sum","bd_no_capacity","bd_no_initial","bd_no_symmetry","bd_sum_root"} :
        methods(kind,dom,config.method);
      for(const auto&method:method_list){
        if(!compatible(method,kind,dom)){if(config.method!="all")throw std::runtime_error("Method is incompatible with objective/domain");continue;}
        const std::string key=s.meta.id+"|"+kind+"|"+kind_name(dom)+"|"+method;
        if(done.count(key)){++skipped;continue;}
        const auto clock0=std::chrono::steady_clock::now();
        const std::clock_t cpu0=std::clock();
        AlgorithmResult r=::run(a,method,kind=="mc",dom=="D",opt);
        r.r.cpu_sec=double(std::clock()-cpu0)/double(CLOCKS_PER_SEC);
        r.r.runtime=rpm::elapsed(clock0);
        if(r.r.validated && r.compression.size()==size_t(a.n)){
          const std::string dir=root+"/schedules/"+solver_name()+"/"+profile+"/"+s.meta.id;
          schedule_csv(dir,kind+"_"+dom+"_"+method,a,r);
        }
        write_result(rf,s,kind,dom,method,r,config);
        done.insert(key);++methods_run;
        std::ostringstream progressline;progressline<<s.meta.id<<" "<<kind<<"/"<<dom<<" "<<method
           <<" status="<<r.r.status<<" proof="<<int(r.r.certified)
           <<" valid="<<int(r.r.validated)
           <<" obj="<<(r.r.incumbent?fmt(r.r.objective,6):"NA")
           <<" LB="<<(r.r.bound>-rpm::INF/2?fmt(r.r.bound,6):"NA")
           <<" gap%="<<(r.r.incumbent&&r.r.gap<rpm::INF/2&&std::isfinite(r.r.gap)?fmt(100*r.r.gap,4):"NA")
           <<" sec="<<fmt(r.r.runtime,3)<<" cpu="<<fmt(r.r.cpu_sec,3)<<" nodes="<<r.r.nodes
           <<" cuts="<<r.r.cuts<<" iterations="<<r.r.iterations<<"\n";
        std::cout<<"\n    "<<progressline.str();progress<<progressline.str();progress.flush();
        if(r.r.incumbent&&!r.r.validated)warn(wf,s.meta.id,kind,dom,method,"INCUMBENT_NOT_VALIDATED");
        if(r.r.runtime>config.seconds+0.05)warn(wf,s.meta.id,kind,dom,method,"OVER_TOTAL_TIME_BUDGET");
        if(r.r.status=="INFEASIBLE" && r.r.certified)
          warn(wf,s.meta.id,kind,dom,method,"CONTRADICTS_VALIDATED_FEASIBLE_ASSIGNMENT");
        if(r.r.certified&&r.r.validated&&r.r.incumbent&&method_is_exact(method)){
          for(const auto &previous:certified){
            if(!approx(previous.second,r.r.objective))warn(wf,s.meta.id,kind,dom,method,
              "CERTIFIED_OPTIMA_DISAGREE_WITH_"+previous.first+": "+std::to_string(previous.second)+" vs "+std::to_string(r.r.objective));
          }
          certified.push_back({method,r.r.objective});
        }
      }
    }
    std::cout<<" methods written; cumulative="<<methods_run<<"\n";
  }
  rf.flush();sf.flush();wf.flush();progress.flush();
  summarize(resultpath,summarypath);
  std::cout<<"\nFINISHED. Screened feasible="<<fea<<", infeasible="<<infea<<", unknown="<<unknown
           <<". New method results="<<methods_run<<", skipped(existing)="<<skipped<<"\n";
  std::cout<<"Input archive: "<<root<<"/instances/\n";
  std::cout<<"Saved results: "<<resultpath<<"\n";
  std::cout<<"Screening: "<<screenpath<<"\n";
  std::cout<<"Warnings: "<<warnpath<<"\n";
  std::cout<<"Grouped statistics: "<<summarypath<<"\n";
  std::cout<<"Progress log: "<<progresspath<<"\n";
  return 0;
 }catch(const std::exception&e){std::cerr<<"BATCH ERROR: "<<e.what()<<"\n";return 2;}
}
}

int main(int argc,char**argv) {
 if(argc==2 && std::string(argv[1])=="--demo") return run_builtin_demo();
 if(argc==1) return batch::run(argc,argv);
 if(std::string(argv[1])=="--bd-ablation" || std::string(argv[1])=="--batch" || std::string(argv[1])=="--pilot" ||
    std::string(argv[1])=="--full" || std::string(argv[1])=="--generate-only" ||
    std::string(argv[1])=="--screen-only") return batch::run(argc,argv);
 return run_cli(argc,argv);
}
