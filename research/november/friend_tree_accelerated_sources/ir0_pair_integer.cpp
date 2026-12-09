// Exact positive lower/upper recurrences, rounded outwards on an integer grid.
// Inputs contain rigorously bounded one-core scores and all-degree barriers.
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using U=std::uint64_t;
using W=__uint128_t;
struct State { U d,c,ql,qu,bar; int nd,nc; };
struct Boundary { U d,c,bar,nu; };
U rounded(W a,W b,bool upper) {
    assert(b>0);
    W v=a/b+(upper && a%b!=0);
    assert(v<=UINT64_MAX);
    return static_cast<U>(v);
}
int main(int argc,char**argv) {
    assert(argc==2);
    auto start=std::chrono::steady_clock::now();
    std::ifstream in(argv[1]);
    std::size_t n,nb; U scale,ml,mh,den; int newborn;
    in>>n>>nb>>scale>>ml>>mh>>den>>newborn;
    assert(scale==(U(1)<<52) && den==1000000000000ULL);
    assert(ml>den/4 && mh<den && n<20000 && nb<20000);
    std::vector<State> x(n);
    for(auto &s:x)in>>s.d>>s.c>>s.ql>>s.qu>>s.bar>>s.nd>>s.nc;
    std::vector<Boundary> b(nb);
    for(auto &s:b)in>>s.d>>s.c>>s.bar>>s.nu;
    assert(in);
    // These explicit limits keep every multiply-and-add below 2^125.
    for(auto&s:x)assert(s.d<=512 && s.c<=s.d && s.qu<=3*scale && s.bar<=3*scale);
    for(auto&s:b)assert(s.d<=512 && s.c<=s.d && s.bar<=3*scale && s.nu<=16*scale);
    std::vector<U> lower(n*n),upper(n*n);
    auto qb=[&](int i,std::size_t j,bool hi)->U {
        if(i>=0)return (hi?upper:lower)[std::size_t(i)*n+j];
        if(!hi)return 0;
        const auto &a=b[std::size_t(-i-1)]; const auto &s=x[j];
        return rounded((W(a.bar)*a.d+W(s.bar)*s.d)*den,W(ml)*a.d*s.d,true);
    };
    for(std::size_t ii=n;ii-->0;){
        const auto&a=x[ii]; U la=a.d-a.c;
        for(std::size_t jj=n;jj-->0;){
            const auto&z=x[jj]; U lz=z.d-z.c;
            U rate=la*z.d*(a.d+1)+lz*a.d*(z.d+1);
            for(int hi=0;hi<2;++hi){
                W numerator=W(a.d)*(hi?a.qu:a.ql)+W(z.d)*(hi?z.qu:z.ql);
                if(la)numerator+=W(la)*z.d*(W(a.d)*qb(a.nd,jj,hi)+qb(a.nc,jj,hi));
                if(lz){
                    auto at=[&](int k)->U{
                        if(k>=0)return (hi?upper:lower)[ii*n+std::size_t(k)];
                        return qb(k,ii,hi);
                    };
                    numerator+=W(lz)*a.d*(W(z.d)*at(z.nd)+at(z.nc));
                }
                U v=rounded(numerator*den,W(hi?ml:mh)*a.d*z.d+W(den)*rate,hi);
                assert(v<32*scale);
                (hi?upper:lower)[ii*n+jj]=v;
            }
            assert(lower[ii*n+jj]<=upper[ii*n+jj]);
        }
    }
    std::vector<U> nl(n),nu(n);
    auto outer=[&](int k,bool hi)->U{
        if(k>=0)return (hi?nu:nl)[std::size_t(k)];
        return hi?b[std::size_t(-k-1)].nu:0;
    };
    for(std::size_t ii=n;ii-->0;){
        const auto&a=x[ii]; U leaves=a.d-a.c;
        if(!leaves)continue;
        for(int hi=0;hi<2;++hi){
            W numerator=W(leaves)*(W(a.d)*outer(a.nd,hi)+outer(a.nc,hi)+qb(a.nc,newborn,hi));
            U v=rounded(numerator*den,W(hi?ml:mh)*a.d+W(den)*leaves*(a.d+1),hi);
            assert(v<32*scale);
            (hi?nu:nl)[ii]=v;
        }
        assert(nl[ii]<=nu[ii]);
    }
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"{\"numerator_lower_integer\":"<<nl[newborn]
             <<",\"numerator_upper_integer\":"<<nu[newborn]
             <<",\"pair_states\":"<<n*n
             <<",\"seconds\":"<<seconds<<"}\n";
}
