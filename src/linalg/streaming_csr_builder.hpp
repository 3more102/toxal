#pragma once

#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::linalg::detail {

// Ordered duplicate reduction without an input triplet buffer. Dense rows
// retain a tree fallback; the sparse path needs only contiguous row bins.
class StreamingCsrBuilder {
public:
    explicit StreamingCsrBuilder(std::size_t rows,std::size_t columns,bool defer_overflow=false)
        : columns_(columns), bins_(rows), defer_overflow_(defer_overflow) {}

    void add(std::size_t row,std::size_t column,double value) {
        if (row>=bins_.size() || column>=columns_)
            throw std::out_of_range("CSR triplet index is outside matrix dimensions.");
        if (!std::isfinite(value))
            throw std::invalid_argument("CSR triplet value must be finite.");
        auto& bin=bins_[row];
        double* destination=nullptr;
        if (bin.large) {
            destination=&(*bin.large)[column];
        } else {
            const auto it=std::lower_bound(bin.small.begin(),bin.small.end(),column,
                [](const Entry& pair,std::size_t key){return pair.first<key;});
            if (it!=bin.small.end() && it->first==column) {
                destination=&it->second;
            } else if (bin.small.size()<small_limit) {
                destination=&bin.small.insert(it,{column,0.0})->second;
            } else {
                bin.large=std::make_unique<RowMap>();
                for (const auto& pair:bin.small) bin.large->emplace_hint(bin.large->end(),pair);
                std::vector<Entry>{}.swap(bin.small);
                destination=&(*bin.large)[column];
            }
        }
        *destination+=value;
        if (!std::isfinite(*destination)) {
            if (!defer_overflow_) throw_overflow();
            // Preserve the thermal path's material/geometry error ordering:
            // consume all remaining callbacks and report at finalization.
            overflow_=true;
        }
    }

    [[nodiscard]] CsrMatrix finish(double tolerance=0.0) && {
        if (overflow_) throw_overflow();
        const auto rows=bins_.size();
        std::vector<std::size_t> offsets(rows+1U,0U),indices;
        std::vector<double> values;
        // A large sparse mesh can otherwise cross a geometric growth
        // boundary while a significant part of its row bins is still live.
        const auto keep=[tolerance](double value) {return std::abs(value)>tolerance;};
        const auto limit=std::min(indices.max_size(),values.max_size());
        std::size_t count=0;
        const auto measure=[&](const auto& row) {
            for (const auto& entry:row) if (keep(entry.second)) {
                if (count==limit) throw std::length_error("Streaming CSR has too many nonzeros.");
                ++count;
            }
        };
        for (const auto& bin:bins_) {
            if (bin.large) measure(*bin.large);
            else measure(bin.small);
        }
        indices.reserve(count);
        values.reserve(count);
        const auto emit=[&](const auto& row) {
            for (const auto& [column,value]:row) if (keep(value)) {
                indices.push_back(column);
                values.push_back(value);
            }
        };
        for (std::size_t i=0;i<rows;++i) {
            auto& bin=bins_[i];
            if (bin.large) {
                emit(*bin.large);
                bin.large.reset();
            } else {
                emit(bin.small);
                std::vector<Entry>{}.swap(bin.small);
            }
            offsets[i+1U]=values.size();
        }
        std::vector<Row>{}.swap(bins_);
        CsrMatrix result;
        result.rows_=rows;
        result.columns_=columns_;
        result.row_offsets_=std::move(offsets);
        result.column_indices_=std::move(indices);
        result.values_=std::move(values);
        return result;
    }

private:
    using RowMap=std::map<std::size_t,double>;
    using Entry=std::pair<std::size_t,double>;
    struct Row {
        std::vector<Entry> small;
        std::unique_ptr<RowMap> large;
    };
    static constexpr std::size_t small_limit=24;
    [[noreturn]] static void throw_overflow() {
        throw std::overflow_error("CSR duplicate accumulation produced a non-finite value.");
    }
    std::size_t columns_;
    std::vector<Row> bins_;
    bool defer_overflow_;
    bool overflow_=false;
};

} // namespace toxal::linalg::detail
