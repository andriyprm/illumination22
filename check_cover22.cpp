// Exact eleven-line certificate verifier for the unequal-weight selection lemma.
// g++ -std=c++17 -O3 -fopenmp check_cover22.cpp -lgmpxx -lgmp -o check_cover22
// ./check_cover22 covers22.txt
// OpenMP is optional. Use OMP_NUM_THREADS to choose the number of workers.
#include <algorithm>
#include <array>
#include <charconv>
#include <limits>
#include <sstream>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>
using namespace std;
using Z = mpz_class;
using Q = mpq_class;
using Mask = uint32_t;
using HPoint = array<Z,6>; // x_1,...,x_4,t,positive denominator
using Row = array<long,6>; // sign convention: row * point <= 0
using Matrix = array<array<Q,3>,3>;
using Key = array<int,4>; // grid denominator and three lower indices
constexpr long R = 1000000;
constexpr long GAP=40; // alpha = 1 - GAP/R
constexpr int CAP = 28;
constexpr Mask LABELS = (1u<<22)-1;

void require(bool ok, const char* why) {
    if (!ok) throw runtime_error(why);
}
int bits(Mask b) { return __builtin_popcount(b); }
Mask bit(int i) { return 1u << i; }
Q mag(const Q& x) { return x>=0 ? x : -x; }

struct Record {
    Key key;
    array<long,3> weight;
    array<long,3> delta;
    array<array<long,3>,3> c;
    array<array<long,4>,11> d;
};

Z eval(const Row& r, const HPoint& p) {
    Z t=0;
    for(int j=0;j<6;++j) if(r[j]!=0) t+=p[j]*r[j];
    return t;
}
void primitive(HPoint& p) {
    Z g=0;
    for(auto &x:p) mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),x.get_mpz_t());
    require(p[5]!=0,"zero denominator");
    if(p[5]<0) g=-g;
    if(g!=1) for(auto &x:p) mpz_divexact(x.get_mpz_t(),x.get_mpz_t(),g.get_mpz_t());
}
struct Vertex {
    HPoint p;
    Mask tight;
};

Z det3(const Row &a, const Row &b, const Row &c, int i, int j, int k) {
    return Z(a[i])*(Z(b[j])*c[k]-Z(b[k])*c[j])
         - Z(a[j])*(Z(b[i])*c[k]-Z(b[k])*c[i])
         + Z(a[k])*(Z(b[i])*c[j]-Z(b[j])*c[i]);
}

// Invert the first four labels via cofactors. Cutting their cone at
// t=19/10 gives the origin and sixteen other vertices.
vector<Vertex> initial(const array<Row,CAP+1>& A) {
    array<array<Z,4>,4> adj;
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
        int rows[3],cols[3]; int r=0,c=0;
        for(int k=0;k<4;++k) {
            if(k!=i) rows[r++]=2*k;
            if(k!=j) cols[c++]=k;
        }
        adj[j][i]=det3(A[rows[0]],A[rows[1]],A[rows[2]],cols[0],cols[1],cols[2]);
        if((i+j)%2) adj[j][i]=-adj[j][i];
    }
    Z det=0;
    for(int i=0;i<4;++i) det+=A[0][i]*adj[i][0];
    require(det!=0,"singular first four labels");
    vector<Vertex> verts;
    verts.push_back({{0,0,0,0,0,1},255u});
    for(int s=0;s<16;++s) {
        HPoint p={0,0,0,0,19*det,10*det};
        Mask tight=bit(CAP);
        for(int i=0;i<4;++i) {
            const int neg=(s>>i)&1;
            tight|=bit(2*i+neg);
            for(int j=0;j<4;++j) p[j]+=(neg?-19L:19L)*R*adj[j][i];
        }
        primitive(p);
        for(int k: {0,1,2,3,4,5,6,7,CAP}) {
            Z t=eval(A[k],p);
            require((tight&bit(k)) ? t==0 : t<0,"incorrect starting vertex");
        }
        verts.push_back({p,tight});
    }
    return verts;
}

// A true edge has at least four common tight inequalities in dimension
// five. Testing extra pairs would be harmless. Here we insist that all
// nonzero vertices remain simple during clipping.
void clip(vector<Vertex>& v, const Row& row, int id) {
    vector<Z> value;
    vector<size_t> neg,pos;
    for(size_t i=0;i<v.size();++i) {
        value.push_back(eval(row,v[i].p));
        if(value.back()<0) neg.push_back(i);
        else if(value.back()>0) pos.push_back(i);
        else {
            require(v[i].p[4]==0,"nonsimple nonzero intersection");
            v[i].tight|=bit(id);
        }
    }
    size_t old=v.size();
    for(size_t i:neg) for(size_t j:pos) {
        Mask common=v[i].tight & v[j].tight;
        if(bits(common)<4) continue;
        require(bits(common)==4,"degenerate edge");
        HPoint p;
        for(int k=0;k<6;++k)
            p[k]=value[j]*v[i].p[k]-value[i]*v[j].p[k];
        primitive(p);
        v.push_back({move(p),common|bit(id)});
    }
    size_t count=0;
    for(size_t i=0;i<v.size();++i) if(i>=old || value[i]<=0) {
        if(count!=i) v[count]=move(v[i]);
        ++count;
    }
    v.resize(count);
}

// Homogeneous polar forms of G=|x|^2-t^2-alpha and of the cut H<=0.
// The G form is multiplied by R and the H form by 1000*R^2, a positive constant.
Z G(const HPoint& p, const HPoint& q) {
    Z g=-p[4]*q[4];
    for(int j=0;j<4;++j) g+=p[j]*q[j];
    return R*g-(R-GAP)*p[5]*q[5];
}
struct Cut {
    const Record& rec;
    Z constant;
    explicit Cut(const Record& r):rec(r) {
        // H = t^2 - sum_i w_i (c_i.x)^2 - (4 - alpha - sum_i w_i + 4 sum_i w_i delta_i)
        // with w in thousandths, c and delta in millionths.
        constant=Z(3000)*R*R+Z(1000)*R*GAP;
        for(int i=0;i<3;++i)
            constant+=Z(r.weight[i])*R*(4*r.delta[i]-R);
    }
    Z H(const HPoint& p, const HPoint& q) const {
        Z h=Z(1000)*R*R*p[4]*q[4]-constant*p[5]*q[5];
        for(int k=0;k<3;++k) {
            Z x=0,y=0;
            for(int i=0;i<3;++i) {
                x+=p[i]*rec.c[k][i];
                y+=q[i]*rec.c[k][i];
            }
            h-=rec.weight[k]*x*y;
        }
        return h;
    }
    // p is strictly inside H<=0, q strictly outside. The homogeneous
    // point p+t*q is on the cut at exactly one t>0.
    bool crossing(const HPoint& p,const HPoint& q,
                  const Z& h0,const Z& h2,const Z& g0,const Z& g2) const {
        if(g2<0) return true; // G convex on this whole edge
        const Z h1=2*H(p,q);
        const Z c=h2*g0-g2*h0;
        const Z l=2*h2*G(p,q)-g2*h1;
        // At the positive root of h0+h1*t+h2*t*t the sign of G
        // is the sign of c+l*t. Compare t with -c/l exactly.
        if(l==0) return c<0;
        if(l>0 && c>=0) return false;
        if(l<0 && c<=0) return true;
        Z test=h0*l*l-h1*c*l+h2*c*c;
        return l>0 ? test>0 : test<0;
    }
};

struct Totals {
    long long cells=0,vertices=0,inside=0,crossings=0;
};
void geometry(const Record& r,Totals& total) {
    array<Row,CAP+1> A{};
    for(int i=0;i<11;++i) {
        Z n2=0;
        for(int j=0;j<4;++j) {
            long z=r.d[i][j];
            require(-R<=z && z<=R,"label coordinate");
            A[2*i][j]=z;
            A[2*i+1][j]=-z;
            n2+=Z(z)*z;
        }
        require(0<n2 && n2<=Z(R)*R,"label length");
        A[2*i][4]=A[2*i+1][4]=-R;
    }
    for(int i=0;i<3;++i) {
        int k=22+2*i;
        for(int j=0;j<3;++j) {
            A[k][j]=r.c[i][j];
            A[k+1][j]=-r.c[i][j];
        }
        A[k][5]=A[k+1][5]=-R-(1733*r.delta[i]+999)/1000;
    }
    A[CAP]={0,0,0,0,10,-19};

    auto v=initial(A);

    for(int k=8;k<CAP;++k) clip(v,A[k],k);
    require(v.size()>=6,"too few vertices");
    Cut cut(r);
    vector<Z> g,h;
    vector<size_t> inside,outside;
    for(size_t i=0;i<v.size();++i) {
        auto& p=v[i].p;
        // Scaling the cone down into the three strips shows that this
        // support bound at the vertices suffices on the whole cone.
        Z norm2=0;
        for(int j=0;j<4;++j) norm2+=p[j]*p[j];
        require(norm2<=9*p[4]*p[4],"support bound");
        h.push_back(cut.H(p,p));
        g.push_back(G(p,p));
        require(h[i]!=0,"vertex on the cut");
        if(h[i]<=0) {
            ++total.inside;
            require(g[i]<0,"vertex test");
            if(h[i]<0) inside.push_back(i);
        } else outside.push_back(i);
    }
    for(size_t i:inside) for(size_t j:outside) {
        Mask common=v[i].tight & v[j].tight;
        if(!(common&LABELS) || bits(common)<4) continue;
        ++total.crossings;
        require(cut.crossing(v[i].p,v[j].p,h[i],h[j],g[i],g[j]),"edge test");
    }
    total.vertices+=v.size();
    ++total.cells;
}

Matrix inverse(Matrix A) {
    Matrix B{};
    for(int i=0;i<3;++i) B[i][i]=1;
    for(int i=0;i<3;++i) {
        Q t=A[i][i];
        require(t>0,"singular Gram matrix");
        for(int j=0;j<3;++j) {
            A[i][j]/=t;
            B[i][j]/=t;
        }
        for(int k=0;k<3;++k) if(k!=i) {
            t=A[k][i];
            for(int j=0;j<3;++j) {
                A[k][j]-=t*A[i][j];
                B[k][j]-=t*B[i][j];
            }
        }
    }
    return B;
}

// Check the error estimates uniformly for the entire correlation box.
void perturbation(const Record& rec) {
    const auto& [n,i,j,k]=rec.key;
    const Q half=Q(1)/(2L*n);
    Matrix middle{}, gram{}, E{};
    for(int a=0;a<3;++a) middle[a][a]=1;
    middle[0][1]=middle[1][0]=(2L*i+1)*half;
    middle[0][2]=middle[2][0]=(2L*j+1)*half;
    middle[1][2]=middle[2][1]=(2L*k+1)*half;
    for(const auto& row:rec.c) for(auto x:row)
        require(-R<=x && x<=R,"nominal coordinate");
    for(int a=0;a<3;++a) for(int b=0;b<3;++b) {
        for(int m=0;m<3;++m)
            gram[a][b]+=Q(rec.c[a][m])*rec.c[b][m]/R/R;
        require(mag(gram[a][b]-middle[a][b])<=Q(4)/R,"Gram rounding");
        if(a==b) require(gram[a][b]<=1,"nominal row length");
        E[a][b]=Q(4)/R;
        if(a!=b) E[a][b]+=half;
    }
    Matrix B=inverse(gram);
    Q inf=0;
    for(auto& row:B) {
        Q sum=0;
        for(auto& x:row) {x=mag(x); sum+=x;}
        if(sum>inf) inf=sum;
    }
    Q rho=(2*half+Q(12)/R)*inf;
    require(rho<1,"perturbation too large");
    for(int a=0;a<3;++a) {
        require(rec.delta[a]>0 && rec.delta[a]<=R,"invalid error");
        Q d=Q(rec.delta[a])/R;
        Q z=0;
        for(int r=0;r<3;++r) for(int t=0;t<3;++t)
            z+=E[a][r]*B[r][t]*E[a][t];
        // z <= d^2 * (1+sqrt(1-rho))^2
        Q y=z/(d*d)-(2-rho);
        require(y<=0 || y*y<=4*(1-rho),"row error bound");
    }
}

// The selection lemma has nine table entries and 39 distinct ordered
// weight profiles. Keep one bit for each profile, including the dominated
// ones. A local certificate can certify many profiles at once.
using Weights = array<long,3>;
using Profiles = uint64_t;


struct Table {
    vector<Weights> profiles;
    vector<int> thresholds;
    array<Profiles,531> required{};
    array<array<Profiles,201>,3> accepts{};

    void add(int threshold, long y, long z) {
        Weights w={z,y,400};
        do {
            profiles.push_back(w);
            thresholds.push_back(threshold);
        } while(next_permutation(w.begin(),w.end()));
    }
    Table() {
        add(310,200,200); add(365,250,250);
        add(420,300,300); add(470,345,345);
        add(380,375,200); add(430,375,250); add(480,375,300);
        add(500,375,345); add(530,375,375);
        require(profiles.size()==39,"profile table");
        for(size_t i=0;i<profiles.size();++i) {
            const Profiles flag=Profiles(1)<<i;
            for(int k=0;k<3;++k)
                for(long w=200;w<=profiles[i][k];++w)
                    accepts[k][w-200]|=flag;
            for(int score=0;score<=thresholds[i];++score) {
                required[score]|=flag;
            }
        }
    }
    Profiles covered(const Weights& w) const {
        return accepts[0][w[0]-200] & accepts[1][w[1]-200] & accepts[2][w[2]-200];
    }
};

// Return ceil(1000 F_min), capped at 531. The c minimizer is z/(40*n^2).
// This formula is used on ordered boxes only. The c interval intersects
// [-j/n,j/n], hence after projecting -31*a*b/40 onto it the minimizing
// |c| is at most b. Consequently the minimized F is nondecreasing first
// in b with a fixed, then in a with b=j/n fixed. See the accompanying note.
int score(const Key& key) {
    const auto [n,i,j,k]=key;
    if(j>i || k>j || k < -1-j) return 531;
    Z z=-Z(31)*i*j, lo=Z(40)*n*k, hi=Z(40)*n*(k+1);
    if(z<lo) z=lo;
    if(z>hi) z=hi;
    Z scale=Z(1600)*n*n;
    Z den=scale*n*n;
    Z num=(Z(i)*i+Z(j)*j)*scale+z*z+Z(62)*i*j*z;
    require(num>=0,"invalid lower bound");
    Z q=(1000*num+den-1)/den;
    return q>530 ? 531 : static_cast<int>(q.get_ui());
}

struct Coverage {
    Table table;
    map<Key,Profiles> records;
    size_t nodes=0;
    void visit(Key key,Profiles prior) {
        ++nodes;
        int s=score(key);
        if(s>530) return;
        auto pos=records.find(key);
        if(pos!=records.end()) prior|=pos->second;
        if(!(table.required[s] & ~prior)) return;
        auto [n,i,j,k]=key;
        if(n>=1024) {
            cerr<<"Missing assignment(s) at "<<n<<" "<<i<<" "<<j<<" "<<k<<"\n";
            throw runtime_error("incomplete certificate");
        }
        for(int a=0;a<2;++a) for(int b=0;b<2;++b) for(int c=0;c<2;++c)
            visit({2*n,2*i+a,2*j+b,2*k+c},prior);
    }
    void check() {
        for(int i=0;i<24;++i) for(int j=0;j<=i;++j)
            for(int k=-1-j;k<=j;++k) visit({32,i,j,k},0);
    }
};

void check_record(const Record& r,Totals& total) {
    const auto [n,i,j,k]=r.key;
    require(n>=32 && n<=1024 && (n&(n-1))==0,"grid denominator");
    require(0<=i && 4L*i<3*n && 0<=j && j<=i && -j-1<=k && k<=j,"indices");
    for(long w:r.weight) require(200<=w && w<=400,"weight bounds");
    perturbation(r);
    geometry(r,total);
}

struct Job {
    Record r;
    Totals t;
    string error;
};
int main(int argc,char** argv) {
    try {
        require(argc==2,"usage: check_cover22 covers22.txt");
        ifstream file(argv[1]);
        require(bool(file),"cannot open input");
        Coverage tree;
        map<int,Totals> stats;
        size_t count=0;
        bool done=false;
        while(!done) {
            vector<Job> batch;
            while(batch.size()<2048) {
                file>>ws;
                if(file.eof()) {done=true;break;}
                Job job{};
                Record& r=job.r;
                for(auto& x:r.key) file>>x;
                for(auto& x:r.weight) file>>x;
                for(auto& x:r.delta) file>>x;
                for(auto& row:r.c) for(auto& x:row) file>>x;
                for(auto& row:r.d) for(auto& x:row) file>>x;
                require(bool(file),"incomplete record");
                batch.push_back(move(job));
            }
            int n=int(batch.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(int i=0;i<n;++i) {
                auto& job=batch[i];
                try { check_record(job.r,job.t); }
                catch(const exception& e) { job.error=e.what(); }
            }
            for(const auto& job:batch) {
                ++count;
                if(!job.error.empty())
                    throw runtime_error("record "+to_string(count)+": "+job.error);
                auto& t=stats[job.r.key[0]];
                t.cells+=job.t.cells; t.vertices+=job.t.vertices;
                t.inside+=job.t.inside; t.crossings+=job.t.crossings;
                tree.records[job.r.key]|=tree.table.covered(job.r.weight);
            }
            if(count%20480==0 && count) cerr<<"Processed "<<count<<" records.\n";
        }
        require(!file.bad(),"input read error");
        tree.check();
        cout<<"Grid, records, vertices, vertices in cut, crossings\n";
        for(auto [n,t]:stats)
            cout<<n<<" "<<t.cells<<" "<<t.vertices<<" "<<t.inside<<" "<<t.crossings<<"\n";
        cout<<tree.records.size()<<" distinct boxes with data, "<<tree.nodes<<" nodes visited.\n";
        cout<<"All "<<count<<" records and all weight assignments verified.\n";
        return 0;
    } catch(const exception& e) {
        cerr<<"FAIL: "<<e.what()<<"\n";
        return 1;
    }
}
