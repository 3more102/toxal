#pragma once

#include "../linalg/ordered_csr_builder.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::physics::detail {

// Maxwell's real system has four blocks [R,-I; I,R]. Each local complex
// coefficient uses one structural lookup. Real is accumulated just once.
// Accumulate the two imaginary signs independently in original input order
// so no assumption about floating-point sign symmetry is needed.
class MaxwellRealBlockBuilder {
    struct Values {
        double re{},im{},neg_im{};
    };
    using Entry=std::pair<std::size_t,Values>;
    using RowMap=std::map<std::size_t,Values>;
    struct Row {
        std::vector<Entry> small;
        std::unique_ptr<RowMap> large;
    };
    static constexpr std::size_t small_limit=24;
    std::vector<Row> rows_;
    bool overflow_{false};
public:
    explicit MaxwellRealBlockBuilder(std::size_t n):rows_(n){}
    void add(std::size_t row,std::size_t column,std::complex<double> value){
        if(row>=rows_.size()||column>=rows_.size())
            throw std::out_of_range("Maxwell coefficient outside edge dimensions.");
        if(!std::isfinite(value.real())||!std::isfinite(value.imag()))
            throw std::invalid_argument("Nonfinite Maxwell block coefficient.");
        if(value.real()==0.0&&value.imag()==0.0)return;
        auto& bin=rows_[row];
        Values* dest=nullptr;
        if(bin.large)dest=&(*bin.large)[column];
        else {
            const auto it=std::lower_bound(bin.small.begin(),bin.small.end(),column,
                [](const Entry& entry,std::size_t key){return entry.first<key;});
            if(it!=bin.small.end()&&it->first==column)dest=&it->second;
            else if(bin.small.size()<small_limit)dest=&bin.small.insert(it,{column,{}})->second;
            else {
                bin.large=std::make_unique<RowMap>();
                for(const auto&entry:bin.small)bin.large->emplace_hint(bin.large->end(),entry);
                std::vector<Entry>{}.swap(bin.small);
                dest=&(*bin.large)[column];
            }
        }
        if(value.real()!=0.0)dest->re+=value.real();
        if(value.imag()!=0.0){dest->im+=value.imag();dest->neg_im+=-value.imag();}
        // Old triplet finalization checked duplicate overflow only after
        // consuming every cell. Keep that failure order.
        if(!std::isfinite(dest->re)||!std::isfinite(dest->im)||!std::isfinite(dest->neg_im))
            overflow_=true;
    }
    [[nodiscard]] linalg::CsrMatrix finish()&&{
        if(overflow_)throw std::overflow_error("CSR duplicate accumulation produced a non-finite value.");
        const auto n=rows_.size();
        if(n>std::numeric_limits<std::size_t>::max()/2)
            throw std::length_error("Maxwell real block has too many rows.");
        std::size_t count=0;
        const auto visit=[](const Row& bin,auto&& fn){
            if(bin.large){for(const auto& entry:*bin.large)fn(entry);}
            else{for(const auto& entry:bin.small)fn(entry);}
        };
        for(const auto&bin:rows_)visit(bin,[&](const auto& entry){
            const auto&v=entry.second;
            const auto more=std::size_t(v.re!=0.0)*2+std::size_t(v.im!=0.0)+std::size_t(v.neg_im!=0.0);
            if(count>std::numeric_limits<std::size_t>::max()-more)
                throw std::length_error("Maxwell real block has too many coefficients.");
            count+=more;
        });
        linalg::detail::OrderedCsrBuilder out(2*n,2*n,count);
        // Canonical left columns precede right columns in each row.
        for(const auto&bin:rows_){
            visit(bin,[&](const auto&e){if(e.second.re!=0.0)out.add(e.first,e.second.re);});
            visit(bin,[&](const auto&e){if(e.second.neg_im!=0.0)out.add(n+e.first,e.second.neg_im);});
            out.end_row();
        }
        for(auto&bin:rows_){
            visit(bin,[&](const auto&e){if(e.second.im!=0.0)out.add(e.first,e.second.im);});
            visit(bin,[&](const auto&e){if(e.second.re!=0.0)out.add(n+e.first,e.second.re);});
            out.end_row();
            bin.large.reset();std::vector<Entry>{}.swap(bin.small);
        }
        return std::move(out).finish();
    }
};
} // namespace toxal::physics::detail
