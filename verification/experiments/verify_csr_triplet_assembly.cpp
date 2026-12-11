#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <vector>

int main(int argc, char** argv) {
    using namespace toxal::linalg;
    const std::string_view mode=argc>1?argv[1]:"ordered";
    const std::string_view size=argc>2?argv[2]:"small";
    if (argc>3 || (mode!="ordered" && mode!="scrambled") ||
        (size!="small" && size!="scale")) return 2;
    const std::size_t side=size=="scale"?64:8;
    const auto plane=side*side,n=side*plane;
    std::vector<Triplet> input;
    input.reserve(10*n);
    std::vector<double> exact(n);
    for (std::size_t i=0;i<n;++i) exact[i]=static_cast<double>((i*41)%103)-51.;
    for (std::size_t j=0;j<n;++j) {
        // n is a power of two; the odd stride visits each row exactly once.
        const auto i=mode=="ordered"?j:(j*65537U+17U)%n;
        std::array<Triplet,10> row{};
        std::size_t count=0;
        const auto push=[&](std::size_t col,double value){row[count++]={i,col,value};};
        push(i,8); push((i+n/2)%n,1); push(i,1);
        if (i%side!=0) push(i-1,-1);
        if (i%side!=side-1) push(i+1,-1);
        if ((i/side)%side!=0) push(i-side,-1);
        if ((i/side)%side!=side-1) push(i+side,-1);
        if (i>=plane) push(i-plane,-1);
        if (i+plane<n) push(i+plane,-1);
        push((i+n/2)%n,-1);
        if (mode=="ordered")
            std::stable_sort(row.begin(),row.begin()+static_cast<std::ptrdiff_t>(count),
                [](const Triplet& a,const Triplet& b){return a.column<b.column;});
        input.insert(input.end(),row.begin(),row.begin()+static_cast<std::ptrdiff_t>(count));
    }
    const auto start=std::chrono::steady_clock::now();
    const auto matrix=CsrMatrix::from_triplets(n,n,input);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const auto values=matrix.multiply(exact);
    for (std::size_t i=0;i<n;++i) {
        double expected=9*exact[i];
        if (i%side!=0) expected-=exact[i-1];
        if (i%side!=side-1) expected-=exact[i+1];
        if ((i/side)%side!=0) expected-=exact[i-side];
        if ((i/side)%side!=side-1) expected-=exact[i+side];
        if (i>=plane) expected-=exact[i-plane];
        if (i+plane<n) expected-=exact[i+plane];
        if (values[i]!=expected) return 1;
    }
    if (matrix.non_zeros()!=n+6*(side-1)*plane) return 1;
    std::uint64_t hash=14695981039346656037ULL;
    matrix.for_each_nonzero([&](std::size_t row,std::size_t col,double value) {
        for (const auto token:{std::uint64_t(row),std::uint64_t(col),std::bit_cast<std::uint64_t>(value)}) {
            hash^=token; hash*=1099511628211ULL;
        }
    });
    std::cout<<"dof="<<n<<" triplets="<<input.size()<<" nnz="<<matrix.non_zeros()
             <<" fingerprint="<<std::hex<<hash<<std::dec
             <<" seconds="<<std::setprecision(12)<<seconds<<'\n';
}
