#include "test_framework.hpp"
#include "../src/physics/maxwell_real_block_builder.hpp"

#include <complex>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using toxal::physics::detail::MaxwellRealBlockBuilder;
using toxal::linalg::CsrMatrix;
using toxal::linalg::Triplet;

TOXAL_TEST(maxwell_compact_block_matches_triplets_with_dense_row_fallback_and_cancellation) {
    constexpr std::size_t n=48;
    MaxwellRealBlockBuilder compact(n);
    std::vector<Triplet> legacy;
    auto add=[&](std::size_t i,std::size_t j,std::complex<double> z) {
        compact.add(i,j,z);
        if(z.real()!=0.){legacy.push_back({i,j,z.real()});legacy.push_back({i+n,j+n,z.real()});}
        if(z.imag()!=0.){legacy.push_back({i,j+n,-z.imag()});legacy.push_back({i+n,j,z.imag()});}
    };
    // Reverse insertion order forces the dense-row fallback, then updates
    // existing keys and adds new keys across the transition.
    for(std::size_t j=47;j>0;--j)add(0,j,{double(j),-double(j)/8.});
    add(0,1,{-1.,.125}); // both accumulated signs cancel exactly
    add(0,47,{1.e20,1.e20});add(0,47,{1.,1.});add(0,47,{-1.e20,-1.e20});
    add(10,9,{0.,0.});add(10,10,{0.,std::numeric_limits<double>::denorm_min()});
    add(47,3,{std::numeric_limits<double>::denorm_min(),0.});
    add(47,3,{-std::numeric_limits<double>::denorm_min(),0.});
    add(0,0,{2.,3.});
    const auto actual=std::move(compact).finish();
    const auto expected=CsrMatrix::from_triplets(2*n,2*n,legacy);
    TOXAL_REQUIRE(actual.exactly_equal(expected));
}

TOXAL_TEST(maxwell_compact_block_rejects_duplicate_overflow_only_at_finish) {
    MaxwellRealBlockBuilder compact(2);
    const double x=std::numeric_limits<double>::max();
    compact.add(0,0,{x,x});
    compact.add(0,0,{x,x}); // both signs overrun, but subsequent cells remain checked
    compact.add(1,1,{1.,0.});
    bool caught=false;
    try{(void)std::move(compact).finish();}
    catch(const std::overflow_error&){caught=true;}
    TOXAL_REQUIRE(caught);
}

TOXAL_TEST(maxwell_compact_block_rejects_nonfinite_or_out_of_range_contributions) {
    MaxwellRealBlockBuilder compact(2);
    bool index=false,nonfinite=false;
    try{compact.add(2,0,{1.,0.});}catch(const std::out_of_range&){index=true;}
    try{compact.add(0,0,{1.,std::numeric_limits<double>::infinity()});}
    catch(const std::invalid_argument&){nonfinite=true;}
    TOXAL_REQUIRE(index&&nonfinite);
    const auto empty=std::move(compact).finish();
    TOXAL_REQUIRE(empty.rows()==4&&empty.columns()==4&&empty.non_zeros()==0);
}
