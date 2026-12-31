#include "fixture.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
using namespace partition_fixture;using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=5)return 2;auto side=static_cast<unsigned>(std::stoul(argv[1])),parts=static_cast<unsigned>(std::stoul(argv[2])),workers=static_cast<unsigned>(std::stoul(argv[3]));bool shuffled=std::stoul(argv[4])!=0;
 auto A=matrix(side,permutation(side,shuffled));auto x=input(A.rows(),3);auto b=contiguous_partition_boundaries(A.rows(),parts);auto start=Clock::now();
 PartitionedCsrOperator op(A,b,workers);double setup=std::chrono::duration<double>(Clock::now()-start).count();auto y=A.multiply(x);
 start=Clock::now();PartitionedCsrProduct r;for(unsigned i=0;i<10;++i)r=op.apply(x);
 double duration=std::chrono::duration<double>(Clock::now()-start).count()/10;
 if(r.values!=y)return 1;const auto&m=op.metrics();
 std::cout<<std::setprecision(17)<<"side,partitions,workers,shuffled,rows,nnz,ghost,peers,payload,ghost_bytes,dot,norm,setup_seconds,apply_mean_seconds\n";
 std::cout<<side<<','<<parts<<','<<workers<<','<<shuffled<<','<<m.rows<<','<<m.coefficients<<','<<m.ghost_values<<','<<m.neighbor_pairs<<','<<m.logical_persistent_payload_bytes<<','<<m.logical_ghost_bytes_per_apply<<','<<r.input_output_dot<<','<<r.output_l2_norm<<','<<setup<<','<<duration<<'\n';
}
