#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>

using std::vector; using std::string;
static constexpr double INF=1e100;

struct Alignment {
  int n=0,L=0,K=4; bool dna=true;
  vector<string> names;
  vector<uint8_t> x;                 // taxon-major; K means missing
  vector<double> freq;
  vector<int> informative;
};

static Alignment read_fasta(const string& path) {
  std::ifstream f(path); if(!f) throw std::runtime_error("cannot open alignment");
  vector<string> names,seqs; string line,cur;
  while(std::getline(f,line)) {
    if(!line.empty() && line.back()=='\r') line.pop_back();
    if(line.empty()) continue;
    if(line[0]=='>') { names.push_back(line.substr(1)); seqs.emplace_back(); }
    else { if(seqs.empty()) throw std::runtime_error("FASTA sequence before header");
      for(char c:line) if(c!=' '&&c!='\t') seqs.back().push_back((char)std::toupper((unsigned char)c)); }
  }
  if(names.size()<3) throw std::runtime_error("need at least three sequences");
  int L=seqs[0].size(); for(auto&s:seqs) if((int)s.size()!=L) throw std::runtime_error("unaligned FASTA");
  bool dna=true; for(auto&s:seqs) for(char c:s) if(string("ACGTURYSWKMBDHVN?-.").find(c)==string::npos) dna=false;
  const string alpha=dna?"ACGT":"ARNDCQEGHILKMFPSTWYV"; int K=alpha.size();
  Alignment a; a.n=names.size(); a.L=L; a.K=K; a.dna=dna; a.names=std::move(names); a.x.resize((size_t)a.n*L,K);
  vector<uint64_t> cnt(K,1);
  for(int i=0;i<a.n;i++) for(int s=0;s<L;s++) {
    char c=seqs[i][s]; if(c=='U'&&dna)c='T'; auto p=alpha.find(c);
    if(p!=string::npos){a.x[(size_t)i*L+s]=p;cnt[p]++;}
  }
  uint64_t tot=std::accumulate(cnt.begin(),cnt.end(),uint64_t(0)); a.freq.resize(K);
  for(int k=0;k<K;k++)a.freq[k]=(double)cnt[k]/tot;
  struct CS { double score; int site; }; vector<CS> cs; cs.reserve(L);
  for(int s=0;s<L;s++) {
    int c[20]{},seen=0; for(int i=0;i<a.n;i++){int z=a.x[(size_t)i*L+s];if(z<K){c[z]++;seen++;}}
    int kinds=0; double h=0; for(int k=0;k<K;k++)if(c[k]){kinds++;double p=(double)c[k]/std::max(1,seen);h-=p*std::log(p);}
    if(kinds>=2 && seen>=std::max(4,a.n/20)) cs.push_back({h*std::sqrt((double)seen/a.n),s});
  }
  std::sort(cs.begin(),cs.end(),[](auto&a,auto&b){return a.score>b.score;});
  for(auto q:cs)a.informative.push_back(q.site);
  if(a.informative.empty()) for(int s=0;s<L;s++)a.informative.push_back(s);
  std::cerr<<"alignment: "<<a.n<<" taxa, "<<a.L<<" sites, "<<(dna?"DNA":"amino acid")<<"\n";
  return a;
}

struct Edge { int u,v; double len; };
struct Tree {
  vector<int> leaf;                  // >=0 alignment taxon, -1 internal
  vector<Edge> edges;
  vector<vector<std::pair<int,int>>> adj; // neighbor, edge id
  int add_node(int tax=-1){leaf.push_back(tax);adj.emplace_back();return leaf.size()-1;}
  int add_edge(int u,int v,double l){int e=edges.size();edges.push_back({u,v,std::max(1e-6,l)});adj[u].push_back({v,e});adj[v].push_back({u,e});return e;}
  void rebuild(){adj.assign(leaf.size(),{});for(int e=0;e<(int)edges.size();e++){auto&q=edges[e];adj[q.u].push_back({q.v,e});adj[q.v].push_back({q.u,e});}}
};

struct Distancer {
  const Alignment&A; vector<int> sites; double alpha;
  Distancer(const Alignment&a,int cap=2048):A(a),alpha(a.dna?1.5:.85){
    if(const char*q=std::getenv("TREEBUILD_ALPHA"))alpha=std::max(.05,std::atof(q));
    int take=std::min(cap,a.L); sites.reserve(take);
    // Uniformly sample the alignment, including invariant sites: conditioning
    // distance estimates on variable columns badly exaggerates divergence.
    for(int j=0;j<take;j++)sites.push_back((size_t)j*a.L/take);
  }
  double operator()(int i,int j) const {
    const uint8_t*x=&A.x[(size_t)i*A.L],*y=&A.x[(size_t)j*A.L];int valid=0,diff=0;
    for(int s:sites){uint8_t a=x[s],b=y[s];if(a<A.K&&b<A.K){valid++;diff+=(a!=b);}}
    int m=valid;if(m<8)return 5.0; double p=(double)diff/m;
    double d;
    if(A.dna){double z=std::max(.015,1.0-4.0*std::min(p,.741)/3.0);d=.75*alpha*(std::pow(z,-1.0/alpha)-1.0);}
    else {double z=std::max(.012,1.0-std::min(p,.985));d=alpha*(std::pow(z,-1.0/alpha)-1.0);}
    // Finite overlap has upward-biased extreme corrections; keep NJ stable.
    return std::min(8.0,std::max(1e-6,d));
  }
};

// Conventional neighbor joining. It is cubic, so it is used on a modest
// backbone and on small, coherent Voronoi groups.
static Tree neighbor_join(const vector<int>& taxa,const Distancer&D,int threads) {
  int n=taxa.size(); Tree t; if(n==1){t.add_node(taxa[0]);return t;}
  int cap=2*n+2; vector<double> dm((size_t)cap*cap); auto at=[&](int i,int j)->double&{return dm[(size_t)i*cap+j];};
  vector<int> active; active.reserve(cap);
  for(int i=0;i<n;i++){t.add_node(taxa[i]);active.push_back(i);}
  #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)at(i,j)=at(j,i)=D(taxa[i],taxa[j]);
  vector<double> rows(cap);
  while(active.size()>3){int m=active.size();std::fill(rows.begin(),rows.end(),0.0);
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int ii=0;ii<m;ii++){int u=active[ii];double z=0;for(int jj=0;jj<m;jj++)z+=at(u,active[jj]);rows[u]=z;}
    double best=INF;int bi=0,bj=1;
    #pragma omp parallel num_threads(threads)
    {double lb=INF;int li=0,lj=1;
      #pragma omp for schedule(static) nowait
      for(int ii=1;ii<m;ii++){int u=active[ii];for(int jj=0;jj<ii;jj++){int v=active[jj];double q=(m-2)*at(u,v)-rows[u]-rows[v];if(q<lb){lb=q;li=ii;lj=jj;}}}
      #pragma omp critical
      if(lb<best){best=lb;bi=li;bj=lj;}
    }
    if(bi<bj)std::swap(bi,bj);int u=active[bi],v=active[bj];double du=.5*at(u,v)+(rows[u]-rows[v])/(2*(m-2));
    double dv=at(u,v)-du;du=std::max(1e-5,du);dv=std::max(1e-5,dv);int w=t.add_node(-1);t.add_edge(w,u,du);t.add_edge(w,v,dv);
    for(int z:active)if(z!=u&&z!=v)at(w,z)=at(z,w)=std::max(1e-6,.5*(at(u,z)+at(v,z)-at(u,v)));
    active.erase(active.begin()+bi);active.erase(active.begin()+bj);active.push_back(w);
  }
  if(active.size()==3){int r=t.add_node(-1),a=active[0],b=active[1],c=active[2];double x=.5*(at(a,b)+at(a,c)-at(b,c));double y=.5*(at(a,b)+at(b,c)-at(a,c));double z=.5*(at(a,c)+at(b,c)-at(a,b));t.add_edge(r,a,std::max(1e-5,x));t.add_edge(r,b,std::max(1e-5,y));t.add_edge(r,c,std::max(1e-5,z));}
  else if(active.size()==2)t.add_edge(active[0],active[1],at(active[0],active[1]));
  return t;
}

static void remove_edge(Tree&t,int eid){t.edges[eid].u=t.edges[eid].v=-1;}

static vector<int> all_taxa(int n){vector<int>x(n);std::iota(x.begin(),x.end(),0);return x;}

static Tree make_start(const Alignment&A,int threads) {
  Distancer D(A,A.L>10000?8192:3072);int n=A.n;
  if(n<=1200)return neighbor_join(all_taxa(n),D,threads);
  int B=std::min(700,std::max(256,(int)(4*std::sqrt((double)n))));
  vector<int> anchors; anchors.reserve(B); anchors.push_back(0);vector<float> adist((size_t)n*B);
  vector<double> near(n,INF);
  // Farthest-first sampling spreads representatives across sequence space.
  for(int k=1;k<B;k++){
    int a=anchors.back();
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int i=0;i<n;i++){float d=D(i,a);adist[(size_t)i*B+k-1]=d;near[i]=std::min(near[i],(double)d);}
    for(int q:anchors)near[q]=-1;int far=std::max_element(near.begin(),near.end())-near.begin();anchors.push_back(far);
  }
  {int a=anchors.back();
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int i=0;i<n;i++)adist[(size_t)i*B+B-1]=D(i,a);
  }
  vector<vector<int>> groups(B); vector<int> owner(n,-1);
  #pragma omp parallel for schedule(dynamic,8) num_threads(threads)
  for(int i=0;i<n;i++){double bd=INF;int bj=0;for(int j=0;j<B;j++){double d=adist[(size_t)i*B+j];if(d<bd){bd=d;bj=j;}}owner[i]=bj;}
  for(int i=0;i<n;i++)groups[owner[i]].push_back(i);
  // Make absolutely sure each representative lives in its own group.
  for(int j=0;j<B;j++)if(owner[anchors[j]]!=j){auto&g=groups[owner[anchors[j]]];g.erase(std::find(g.begin(),g.end(),anchors[j]));groups[j].push_back(anchors[j]);}
  std::cerr<<"starting tree: "<<B<<"-taxon NJ backbone; largest local group ";int mx=0;for(auto&g:groups)mx=std::max(mx,(int)g.size());std::cerr<<mx<<"\n";
  Tree out=neighbor_join(anchors,D,threads);
  for(int j=0;j<B;j++) if(groups[j].size()>1) {
    Tree loc=neighbor_join(groups[j],D,1);int old=-1;for(int u=0;u<(int)out.leaf.size();u++)if(out.leaf[u]==anchors[j]){old=u;break;}
    int pe=-1,parent=-1;for(auto [v,e]:out.adj[old])if(out.edges[e].u>=0){pe=e;parent=v;break;} double plen=out.edges[pe].len;remove_edge(out,pe);
    vector<int> mp(loc.leaf.size(),-1);int al=-1;
    for(int u=0;u<(int)loc.leaf.size();u++){if(loc.leaf[u]==anchors[j]){mp[u]=old;al=u;}else mp[u]=out.add_node(loc.leaf[u]);}
    for(int u=0;u<(int)loc.leaf.size();u++)if(mp[u]<0)mp[u]=out.add_node(-1);
    int q=-1;double qlen=.01;
    for(auto&e:loc.edges){if(e.u==al||e.v==al){q=mp[e.u==al?e.v:e.u];qlen=e.len;}else out.add_edge(mp[e.u],mp[e.v],e.len);}
    int x=out.add_node(-1);out.add_edge(x,old,std::max(1e-5,qlen*.5));out.add_edge(x,q,std::max(1e-5,qlen*.5));out.add_edge(x,parent,std::max(1e-5,plen));
  }
  vector<Edge> clean;for(auto&e:out.edges)if(e.u>=0)clean.push_back(e);out.edges.swap(clean);out.rebuild();return out;
}

struct Likelihood {
  const Alignment&A; Tree&T; int threads,K,S,E;vector<int> sites;vector<float> msg,logScale;
  vector<int> parent,pedge,order,agroup;vector<double> eval,evec,gmass;double aaWithin=1.5,rateValue[4]={.0741882751,.3635301963,.9248684075,2.6374131211};
  Likelihood(const Alignment&a,Tree&t,int th):A(a),T(t),threads(th),K(a.K){estimate_rates();select_sites();if(A.dna)fit_gtr();else init_amino();}
  void estimate_rates(){
    vector<std::pair<int,int>> pairs;for(int u=0;u<(int)T.leaf.size();u++)if(T.leaf[u]<0){vector<int>q;for(auto [v,e]:T.adj[u])if(T.leaf[v]>=0)q.push_back(T.leaf[v]);if(q.size()>=2)pairs.push_back({q[0],q[1]});}
    double sum=0,sum2=0,noise=0;int used=0,minPairs=std::max(3,(int)pairs.size()/30);
    for(int s=0;s<A.L;s++){int m=0,d=0;for(auto [x,y]:pairs){int a=A.x[(size_t)x*A.L+s],b=A.x[(size_t)y*A.L+s];if(a<K&&b<K){m++;d+=(a!=b);}}if(m>=minPairs){double p=(double)d/m;sum+=p;sum2+=p*p;noise+=p*(1-p)/m;used++;}}
    double rawAlpha=1,alpha=.7;if(used>2){double mean=sum/used,var=sum2/used-mean*mean-noise/used;if(var>1e-9)rawAlpha=mean*mean/var;alpha=std::min(3.,std::max(.4,.50*rawAlpha+.15));}
    const double shapes[8]={.4,.5,.7,1.,1.3,1.5,2.,3.};
    const double grids[8][4]={{.016714406,.181756098,.731280643,3.070248853},{.033387753,.251915918,.820268482,2.894427847},{.074188275,.363530196,.924868408,2.637413121},{.136953783,.476751856,1.,2.386294361},{.192709315,.551486689,1.036146236,2.219657760},{.225322540,.588556400,1.050421700,2.135699360},{.293274720,.655013680,1.069989660,1.981721950},{.389261900,.731527940,1.082516090,1.796694070}};
    int best=0;for(int q=1;q<8;q++)if(std::fabs(std::log(shapes[q]/alpha))<std::fabs(std::log(shapes[best]/alpha)))best=q;for(int q=0;q<4;q++)rateValue[q]=grids[best][q];
    std::cerr<<"rate heterogeneity: moment alpha "<<std::setprecision(3)<<rawAlpha<<", using gamma shape "<<shapes[best]<<"\n";
  }
  void select_sites(){
    if(const char*q=std::getenv("TREEBUILD_RATES")){double a,b,c,d;if(std::sscanf(q,"%lf,%lf,%lf,%lf",&a,&b,&c,&d)==4){rateValue[0]=a;rateValue[1]=b;rateValue[2]=c;rateValue[3]=d;}}
    // Bound both arithmetic and memory. Long supermatrices still retain many thousands of sites.
    long long target= A.dna?260000000LL:320000000LL;int maxS=(int)std::max(64LL,target/std::max(1LL,(long long)A.n*K));
    long long memS=5000000000LL/std::max(1LL,64LL*A.n*(K+1LL));maxS=std::min(maxS,(int)std::max(64LL,memS));
    maxS=std::min(maxS,A.dna?10000:8192);
    S=std::min(A.L,maxS);sites.reserve(S);
    for(int i=0;i<S;i++)sites.push_back((size_t)i*A.L/S);
    std::cerr<<"likelihood search: "<<S<<" sites, discrete-gamma(4) rates\n";
  }
  void fit_gtr(){
    // Estimate relative exchangeabilities from the closest pairs supplied by
    // starting-tree cherries. Shrinkage controls noise on short alignments.
    double cnt[4][4]{};int pairs=0;
    for(int u=0;u<(int)T.leaf.size();u++)if(T.leaf[u]<0){vector<int>q;for(auto [v,e]:T.adj[u])if(T.leaf[v]>=0)q.push_back(T.leaf[v]);if(q.size()>=2){pairs++;for(int s=0;s<A.L;s++){int x=A.x[(size_t)q[0]*A.L+s],y=A.x[(size_t)q[1]*A.L+s];if(x<4&&y<4&&x!=y)cnt[std::min(x,y)][std::max(x,y)]++;}}}
    if(pairs<3)for(int p=1;p<A.n;p+=2){pairs++;for(int s=0;s<A.L;s++){int x=A.x[(size_t)(p-1)*A.L+s],y=A.x[(size_t)p*A.L+s];if(x<4&&y<4&&x!=y)cnt[std::min(x,y)][std::max(x,y)]++;}}
    vector<double> raw;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)raw.push_back((cnt[i][j]+20.0*A.freq[i]*A.freq[j])/(A.freq[i]*A.freq[j]));
    double gm=0;for(double x:raw)gm+=std::log(std::max(1e-9,x));gm=std::exp(gm/6);double shrink=.45;if(const char*q=std::getenv("TREEBUILD_GTR_SHRINK"))shrink=std::atof(q);
    double Q[4][4]{},r6[6];int z=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){double r=std::pow(raw[z]/gm,shrink);r6[z++]=std::min(5.,std::max(.2,r));Q[i][j]=r*A.freq[j];Q[j][i]=r*A.freq[i];}
    for(int i=0;i<4;i++){for(int j=0;j<4;j++)if(i!=j)Q[i][i]-=Q[i][j];}
    double scale=0;for(int i=0;i<4;i++)scale-=A.freq[i]*Q[i][i];for(int i=0;i<4;i++)for(int j=0;j<4;j++)Q[i][j]/=scale;
    double M[4][4]{};for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]=std::sqrt(A.freq[i])*Q[i][j]/std::sqrt(A.freq[j]);
    evec.assign(16,0);for(int i=0;i<4;i++)evec[i*4+i]=1;
    for(int it=0;it<80;it++){int p=0,q=1;double mx=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(std::fabs(M[i][j])>mx){mx=std::fabs(M[i][j]);p=i;q=j;}if(mx<1e-13)break;double phi=.5*std::atan2(2*M[p][q],M[q][q]-M[p][p]),c=std::cos(phi),s=std::sin(phi),app=M[p][p],aqq=M[q][q],apq=M[p][q];
      for(int k=0;k<4;k++)if(k!=p&&k!=q){double x=M[k][p],y=M[k][q];M[k][p]=M[p][k]=c*x-s*y;M[k][q]=M[q][k]=s*x+c*y;}M[p][p]=c*c*app-2*s*c*apq+s*s*aqq;M[q][q]=s*s*app+2*s*c*apq+c*c*aqq;M[p][q]=M[q][p]=0;
      for(int k=0;k<4;k++){double x=evec[k*4+p],y=evec[k*4+q];evec[k*4+p]=c*x-s*y;evec[k*4+q]=s*x+c*y;}
    }
    eval.resize(4);for(int i=0;i<4;i++)eval[i]=M[i][i];std::cerr<<"GTR rates:";for(double r:r6)std::cerr<<' '<<std::setprecision(3)<<r;std::cerr<<" ("<<pairs<<" close pairs)\n";
  }
  void trans(double time,double*P)const{
    for(int i=0;i<4;i++){double rows=0;for(int j=0;j<4;j++){double x=0;for(int m=0;m<4;m++)x+=evec[i*4+m]*std::exp(eval[m]*time)*evec[j*4+m];x*=std::sqrt(A.freq[j]/A.freq[i]);P[i*4+j]=std::max(0.,x);rows+=P[i*4+j];}for(int j=0;j<4;j++)P[i*4+j]/=rows;}
  }
  void init_amino(){
    // Five biochemical classes add preferential conservative exchanges to
    // the empirical-frequency amino-acid model, while retaining an O(20)
    // pruning update (a compact empirical reversible model).
    const int g[20]={0,2,1,3,4,1,3,4,2,0,0,2,0,0,4,1,1,0,0,0};agroup.assign(g,g+20);gmass.assign(5,0);for(int i=0;i<20;i++)gmass[g[i]]+=A.freq[i];if(const char*q=std::getenv("TREEBUILD_AA_WITHIN"))aaWithin=std::max(0.,std::atof(q));
    std::cerr<<"amino model: empirical frequencies, biochemical exchange factor "<<aaWithin<<"\n";
  }
  void aa_coeff(double time,double&wi,double&wg,double&wa)const{
    double ng=1,nw=1;for(int i=0;i<20;i++){ng-=A.freq[i]*A.freq[i];nw-=A.freq[i]*A.freq[i]/gmass[agroup[i]];}double scale=std::max(.1,ng+aaWithin*nw),ea=std::exp(-time/scale),eb=std::exp(-aaWithin*time/scale);wi=ea*eb;wg=ea*(1-eb);wa=1-ea;
  }
  void orient(){int N=T.leaf.size();parent.assign(N,-2);pedge.assign(N,-1);order.clear();int root=0;while(root<N&&T.leaf[root]>=0)root++;if(root==N)root=0;parent[root]=-1;order.push_back(root);
    for(size_t q=0;q<order.size();q++){int u=order[q];for(auto [v,e]:T.adj[u])if(parent[v]==-2){parent[v]=u;pedge[v]=e;order.push_back(v);}}
  }
  inline int dir(int eid,int source)const{return 2*eid+(T.edges[eid].u==source?0:1);}
  void messages(){orient();E=T.edges.size();size_t vectors=(size_t)S*4*2*E;msg.assign(vectors*K,0);logScale.assign(vectors,0);
    vector<double> pcache;if(A.dna){pcache.resize((size_t)E*4*16);for(int e=0;e<E;e++)for(int c=0;c<4;c++)trans(T.edges[e].len*rateValue[c],&pcache[((size_t)e*4+c)*16]);}
    #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
    for(int zz=0;zz<S;zz++)for(int rc=0;rc<4;rc++){
      float*base=&msg[((size_t)zz*4+rc)*2*E*K];float*sbase=&logScale[((size_t)zz*4+rc)*2*E];int site=sites[zz];double rr=rateValue[rc];
      auto send=[&](int u,int v,int e){float tmp[20];double inherited=0;
        if(T.leaf[u]>=0){int q=A.x[(size_t)T.leaf[u]*A.L+site];for(int k=0;k<K;k++)tmp[k]=(q>=K||q==k)?1.f:0.f;}
        else {for(auto [w,we]:T.adj[u])if(w!=v)inherited+=sbase[dir(we,w)];for(int k=0;k<K;k++){float z=1;for(auto [w,we]:T.adj[u])if(w!=v)z*=base[(size_t)dir(we,w)*K+k];tmp[k]=z;}}
        float mx=0;int od=dir(e,u);float*out=base+(size_t)od*K;
        if(A.dna){const double*P=&pcache[((size_t)e*4+rc)*16];for(int j=0;j<4;j++){double x=0;for(int i=0;i<4;i++)x+=P[j*4+i]*tmp[i];out[j]=x;mx=std::max(mx,out[j]);}}
        else{double wi,wg,wa,av=0,gav[5]{};aa_coeff(rr*T.edges[e].len,wi,wg,wa);for(int k=0;k<K;k++){av+=A.freq[k]*tmp[k];gav[agroup[k]]+=A.freq[k]*tmp[k];}for(int k=0;k<K;k++){out[k]=(float)(wi*tmp[k]+wg*gav[agroup[k]]/gmass[agroup[k]]+wa*av);mx=std::max(mx,out[k]);}}
        if(mx>0){for(int k=0;k<K;k++)out[k]/=mx;sbase[od]=(float)(inherited+std::log(mx));}else{sbase[od]=-1e30f;}
      };
      for(int oi=(int)order.size()-1;oi>0;oi--){int u=order[oi];send(u,parent[u],pedge[u]);}
      for(int u:order)for(auto [v,e]:T.adj[u])if(parent[v]==u)send(u,v,e);
    }
  }
  double quartet(int a,int ea,int b,int eb,int c,int ec,int d,int ed,double len)const{
    double score=0;
    double pm[64];if(A.dna)for(int q=0;q<4;q++)trans(len*rateValue[q],pm+16*q);
    for(int z=0;z<S;z++){double lv[4];
      for(int rc=0;rc<4;rc++){const float*base=&msg[((size_t)z*4+rc)*2*E*K];const float*sbase=&logScale[((size_t)z*4+rc)*2*E];const float*A1=base+(size_t)dir(ea,a)*K,*B1=base+(size_t)dir(eb,b)*K,*C1=base+(size_t)dir(ec,c)*K,*D1=base+(size_t)dir(ed,d)*K;double v=0;
        if(A.dna){double x[4],y[4];for(int k=0;k<4;k++){x[k]=A1[k]*B1[k];y[k]=C1[k]*D1[k];}const double*P=pm+16*rc;for(int i=0;i<4;i++){double py=0;for(int j=0;j<4;j++)py+=P[i*4+j]*y[j];v+=A.freq[i]*x[i]*py;}}
        else{double px=0,py=0,diag=0,gx[5]{},gy[5]{};for(int k=0;k<K;k++){double x=A1[k]*B1[k],y=C1[k]*D1[k];px+=A.freq[k]*x;py+=A.freq[k]*y;diag+=A.freq[k]*x*y;gx[agroup[k]]+=A.freq[k]*x;gy[agroup[k]]+=A.freq[k]*y;}double wi,wg,wa,grp=0;aa_coeff(rateValue[rc]*len,wi,wg,wa);for(int g=0;g<5;g++)grp+=gx[g]*gy[g]/gmass[g];v=wi*diag+wg*grp+wa*px*py;}
        double sc=sbase[dir(ea,a)]+sbase[dir(eb,b)]+sbase[dir(ec,c)]+sbase[dir(ed,d)];lv[rc]=std::log(std::max(v,1e-35))+sc;
      }
      double mx=*std::max_element(lv,lv+4),sum=0;for(double q:lv)sum+=std::exp(q-mx);score+=mx+std::log(sum*.25);
    }
    return score;
  }
  double edge_score(int e,double len)const{
    int u=T.edges[e].u,v=T.edges[e].v;double score=0;
    double pm[64];if(A.dna)for(int q=0;q<4;q++)trans(len*rateValue[q],pm+16*q);
    for(int z=0;z<S;z++){double lv[4];
      for(int rc=0;rc<4;rc++){const float*base=&msg[((size_t)z*4+rc)*2*E*K];const float*sbase=&logScale[((size_t)z*4+rc)*2*E];double x[20],y[20],sc=0;
        for(int k=0;k<K;k++){
          if(T.leaf[u]>=0){int q=A.x[(size_t)T.leaf[u]*A.L+sites[z]];x[k]=(q>=K||q==k)?1:0;}else{x[k]=1;for(auto [w,we]:T.adj[u])if(w!=v)x[k]*=base[(size_t)dir(we,w)*K+k];}
          if(T.leaf[v]>=0){int q=A.x[(size_t)T.leaf[v]*A.L+sites[z]];y[k]=(q>=K||q==k)?1:0;}else{y[k]=1;for(auto [w,we]:T.adj[v])if(w!=u)y[k]*=base[(size_t)dir(we,w)*K+k];}
        }
        if(T.leaf[u]<0)for(auto [w,we]:T.adj[u])if(w!=v)sc+=sbase[dir(we,w)];if(T.leaf[v]<0)for(auto [w,we]:T.adj[v])if(w!=u)sc+=sbase[dir(we,w)];
        double vl=0;if(A.dna){const double*P=pm+16*rc;for(int i=0;i<4;i++){double py=0;for(int j=0;j<4;j++)py+=P[i*4+j]*y[j];vl+=A.freq[i]*x[i]*py;}}
        else{double px=0,py=0,diag=0,gx[5]{},gy[5]{};for(int k=0;k<K;k++){px+=A.freq[k]*x[k];py+=A.freq[k]*y[k];diag+=A.freq[k]*x[k]*y[k];gx[agroup[k]]+=A.freq[k]*x[k];gy[agroup[k]]+=A.freq[k]*y[k];}double wi,wg,wa,grp=0;aa_coeff(rateValue[rc]*len,wi,wg,wa);for(int g=0;g<5;g++)grp+=gx[g]*gy[g]/gmass[g];vl=wi*diag+wg*grp+wa*px*py;}
        lv[rc]=std::log(std::max(vl,1e-35))+sc;
      }
      double mx=*std::max_element(lv,lv+4),sum=0;for(double q:lv)sum+=std::exp(q-mx);score+=mx+std::log(sum*.25);
    }return score;
  }
  void optimize_edges(){messages();vector<double> best(E);
    #pragma omp parallel for schedule(dynamic,4) num_threads(threads)
    for(int e=0;e<E;e++){double old=T.edges[e].len,ls[7]={std::max(1e-6,old*.15),std::max(1e-6,old*.35),std::max(1e-6,old*.7),old,std::min(8.,old*1.4),std::min(8.,old*2.2),std::min(8.,old*4.)};double bs=-INF,bl=old;for(double l:ls){double q=edge_score(e,l);if(q>bs){bs=q;bl=l;}}best[e]=bl;}
    for(int e=0;e<E;e++)T.edges[e].len=best[e];std::cerr<<"branch lengths: likelihood-optimized all "<<E<<" edges\n";
  }
  struct Move{int edge,kind;double gain,len;};
  int nni_round(){messages();vector<Move> cand;int intern=0;vector<Move> proposed(E,{-1,0,0,0});double minGain=.05;if(const char*q=std::getenv("TREEBUILD_MIN_GAIN"))minGain=std::atof(q);
    #pragma omp parallel for schedule(dynamic,4) num_threads(threads)
    for(int e=0;e<E;e++){auto ed=T.edges[e];int u=ed.u,v=ed.v;if(T.leaf[u]>=0||T.leaf[v]>=0||T.adj[u].size()!=3||T.adj[v].size()!=3)continue;
      vector<std::pair<int,int>> U,V;for(auto x:T.adj[u])if(x.first!=v)U.push_back(x);for(auto x:T.adj[v])if(x.first!=u)V.push_back(x);
      int a=U[0].first,ea=U[0].second,b=U[1].first,eb=U[1].second,c=V[0].first,ec=V[0].second,d=V[1].first,ed2=V[1].second;
      double lens[5]={std::max(1e-5,T.edges[e].len*.35),std::max(1e-5,T.edges[e].len*.7),T.edges[e].len,std::min(5.,T.edges[e].len*1.5),std::min(5.,T.edges[e].len*2.5)};
      double s0=-INF,s1=-INF,s2=-INF,l0=lens[2],l1=lens[2],l2=lens[2];for(double l:lens){double z0=quartet(a,ea,b,eb,c,ec,d,ed2,l);if(z0>s0){s0=z0;l0=l;}double z1=quartet(a,ea,c,ec,b,eb,d,ed2,l);if(z1>s1){s1=z1;l1=l;}double z2=quartet(a,ea,d,ed2,b,eb,c,ec,l);if(z2>s2){s2=z2;l2=l;}}
      T.edges[e].len=l0;if(s1>s0+minGain||s2>s0+minGain)proposed[e]={e,s1>s2?1:2,std::max(s1,s2)-s0,s1>s2?l1:l2};
    }
    for(int e=0;e<E;e++)if(T.leaf[T.edges[e].u]<0&&T.leaf[T.edges[e].v]<0){intern++;if(proposed[e].edge>=0)cand.push_back(proposed[e]);}
    std::sort(cand.begin(),cand.end(),[](auto&a,auto&b){return a.gain>b.gain;});vector<char> used(T.leaf.size());int accepted=0,batch=std::numeric_limits<int>::max();if(const char*q=std::getenv("TREEBUILD_BATCH"))batch=std::max(1,std::atoi(q));
    for(auto&m:cand){auto ed=T.edges[m.edge];int u=ed.u,v=ed.v;vector<std::pair<int,int>>U,V;for(auto x:T.adj[u])if(x.first!=v)U.push_back(x);for(auto x:T.adj[v])if(x.first!=u)V.push_back(x);int a=U[0].first,c=(m.kind==1?V[1].first:V[0].first);int ea=U[0].second,ec=-1;for(auto x:V)if(x.first==c)ec=x.second;
      if(used[u]||used[v]||used[a]||used[c])continue;used[u]=used[v]=used[a]=used[c]=1;
      Edge&Ae=T.edges[ea];if(Ae.u==u)Ae.u=v;else Ae.v=v;Edge&Ce=T.edges[ec];if(Ce.u==v)Ce.u=u;else Ce.v=u;T.edges[m.edge].len=m.len;accepted++;if(accepted>=batch)break;
    }
    T.rebuild();std::cerr<<"NNI: "<<accepted<<" accepted of "<<intern<<" internal edges\n";return accepted;
  }
};

static string quote_name(const string&s){bool safe=!s.empty();for(char c:s)if(std::isspace((unsigned char)c)||string("()[],:;'\"").find(c)!=string::npos)safe=false;if(safe)return s;string q="'";for(char c:s){q+=c;if(c=='\'')q+='\'';}return q+"'";}
static void emit_sub(std::ostream&o,const Tree&t,const Alignment&A,int u,int p){if(t.leaf[u]>=0)o<<quote_name(A.names[t.leaf[u]]);else{o<<'(';bool first=true;for(auto[v,e]:t.adj[u])if(v!=p){if(!first)o<<',';first=false;emit_sub(o,t,A,v,u);o<<':'<<std::fixed<<std::setprecision(7)<<std::max(1e-6,t.edges[e].len);}o<<')';}}
static void write_tree(const string&path,const Tree&t,const Alignment&A){std::ofstream o(path);if(!o)throw std::runtime_error("cannot create output tree");int root=0;while(root<(int)t.leaf.size()&&t.leaf[root]>=0)root++;emit_sub(o,t,A,root,-1);o<<";\n";}

int main(int argc,char**argv){try{if(argc<4){std::cerr<<"usage: treebuild msa.fasta out.nwk threads\n";return 2;}int th=std::max(1,std::atoi(argv[3]));omp_set_num_threads(th);Alignment A=read_fasta(argv[1]);Tree T=make_start(A,th);write_tree(argv[2],T,A);Likelihood lk(A,T,th);int rounds=A.n>1200?12:5;if(A.n<200)rounds=3;if(const char*q=std::getenv("TREEBUILD_ROUNDS"))rounds=std::max(0,std::atoi(q));for(int r=0;r<rounds;r++){int n=lk.nni_round();write_tree(argv[2],T,A);if(n==0)break;}lk.optimize_edges();write_tree(argv[2],T,A);return 0;}catch(const std::exception&e){std::cerr<<"treebuild: "<<e.what()<<"\n";return 1;}}
