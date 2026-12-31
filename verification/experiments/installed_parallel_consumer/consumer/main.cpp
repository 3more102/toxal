#include <toxal/linalg/csr_matrix.hpp>
#include <algorithm>
#include <bit>
#include <cfenv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using toxal::linalg::CsrMatrix;
using toxal::linalg::Triplet;
void require(bool ok,const char* note){if(!ok)throw std::runtime_error(note);}
int main(){
 constexpr std::size_t rows=16384, cols=64;
 std::vector<double> input(cols);
 for(std::size_t j=0;j<cols;++j)input[j]=static_cast<double>(static_cast<int>(j%11)-5);
 std::vector<Triplet> entries;
 std::vector<double> expected(rows);
 // All ordinary values are small exactly represented integers; oracle performs
 // each mathematical dot product in signed integer arithmetic independently.
 for(std::size_t i=0;i<rows;++i){
  std::int64_t exact=0;
  for(std::size_t j=0;j<cols;++j){
   if((i%19==0)||((i+j*3)%7!=0))continue;
   const auto a=static_cast<int>((i*5+j*11)%13)-6;
   if(a==0)continue;
   entries.push_back({i,j,static_cast<double>(a)});
   exact+=a*(static_cast<int>(j%11)-5);
  }
  expected[i]=static_cast<double>(exact);
 }
 const auto A=CsrMatrix::from_triplets(rows,cols,entries);
 const auto serial=A.multiply(input);
 std::size_t checked=0;
 for(std::size_t workers:{1,2,4,8,16,32}){
  const auto a=A.multiply_parallel(input,workers);
  const auto b=A.multiply_parallel(input,workers);
  require(a.workers_used()==workers,"worker count mismatch");
  require(a.row_boundaries==b.row_boundaries,"unstable partition");
  require(a.row_boundaries.front()==0&&a.row_boundaries.back()==rows,"coverage");
  require(std::adjacent_find(a.row_boundaries.begin(),a.row_boundaries.end(),
    [](auto x,auto y){return x>=y;})==a.row_boundaries.end(),"overlap/empty partition");
  for(std::size_t i=0;i<rows;++i){
   require(a.values[i]==expected[i],"integer oracle mismatch");
   require(std::bit_cast<std::uint64_t>(a.values[i])==
           std::bit_cast<std::uint64_t>(serial[i]),"serial bit mismatch");
   require(std::bit_cast<std::uint64_t>(a.values[i])==
           std::bit_cast<std::uint64_t>(b.values[i]),"repeat bit mismatch");
   ++checked;
  }
  std::cout<<"workers="<<workers<<" actual="<<a.workers_used()<<" rows="<<rows<<"\n";
 }
 auto small=CsrMatrix::from_triplets(1,1,{{0,0,3}});
 require(small.multiply_parallel(std::vector<double>{2},32).workers_used()==1,"small fallback");
 auto empty=CsrMatrix::from_triplets(0,cols,{});
 require(empty.multiply_parallel(input,32).workers_used()==0,"empty fallback");
 bool invalid=false;try{(void)A.multiply_parallel(input,0);}catch(const std::invalid_argument&){invalid=true;}
 require(invalid,"invalid worker count");
 const auto old=std::fegetround();
 if(std::fesetround(FE_DOWNWARD)==0){
  const auto fallback=A.multiply_parallel(input,8);
  require(fallback.workers_used()==1,"non-nearest rounding fallback");
  require(std::fesetround(old)==0,"restore rounding");
 }
 std::cout<<"exact integer/serial/repeat rows="<<checked<<" ; native consumer arithmetic PASS\n";
}
