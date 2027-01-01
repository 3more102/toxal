// Timings are explicitly host-specific, not deterministic science artifacts.
#include "toxal/linalg/verified_gmres.hpp"
#include <chrono>
#include <iostream>
#include <vector>
using namespace toxal::linalg;
int main(){
    using Clock=std::chrono::steady_clock;
    std::cout<<"n,repeat,method,microseconds,iterations,accepted\n";
    for(std::size_t n:{128,512,2048,8192}){
        std::vector<Triplet> entries;std::vector<double>b(n);
        for(std::size_t i=0;i<n;++i){
            entries.push_back({i,i,12});b[i]=12;
            if(i>0){entries.push_back({i,i-1,-2});b[i]-=2;}
            if(i+1<n){entries.push_back({i,i+1,3});b[i]+=3;}
        }
        const auto a=CsrMatrix::from_triplets(n,n,entries);
        VerifiedGmresOptions o;o.absolute_tolerance=1e-10;o.relative_tolerance=0;
        for(int i=0;i<6;++i){
            auto start=Clock::now();
            const auto old=solve_gmres(a,b,{{1000,0,1e-10,o.preconditioner},30});
            auto middle=Clock::now();
            const auto checked=solve_verified_gmres(a,b,o);
            auto end=Clock::now();
            if(!old.converged||!checked.converged)return 1;
            const auto us=[](auto dt){return std::chrono::duration<double,std::micro>(dt).count();};
            if(i!=0){
                std::cout<<n<<','<<i<<",legacy,"<<us(middle-start)<<','<<old.iterations<<','<<old.converged<<'\n';
                std::cout<<n<<','<<i<<",verified,"<<us(end-middle)<<','<<checked.total_inner_iterations<<','<<checked.converged<<'\n';
            }
        }
    }
}
