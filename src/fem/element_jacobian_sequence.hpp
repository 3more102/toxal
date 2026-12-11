#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::fem::detail {

// Exact cache for validated finite positive determinants. Identical
// consecutive values share a run; bound the cost of irregular meshes.
class ElementJacobianSequence {
public:
    explicit ElementJacobianSequence(std::size_t expected=0)
        : expected_(expected),
          run_limit_(std::max<std::size_t>(1U,std::min<std::size_t>(32768U,expected/4U))) {}

    void append(double jacobian) {
        if (size_>=expected_) throw std::logic_error("Too many thermal Jacobians.");
        if (!dense_.empty()) {
            dense_.push_back(jacobian);
        } else if (!runs_.empty() && runs_.back().jacobian==jacobian) {
            ++runs_.back().end;
        } else if (runs_.size()<run_limit_) {
            runs_.push_back({size_+1U,jacobian});
        } else {
            std::vector<double> dense;
            dense.reserve(expected_);
            for (const auto& run:runs_) {
                dense.insert(dense.end(),run.end-dense.size(),run.jacobian);
            }
            dense.push_back(jacobian);
            dense_=std::move(dense);
            std::vector<Run>{}.swap(runs_);
        }
        ++size_;
    }

    [[nodiscard]] std::size_t size() const noexcept {return size_;}
    [[nodiscard]] std::size_t run_count() const noexcept {return runs_.size();}
    [[nodiscard]] bool is_dense() const noexcept {return !dense_.empty();}

    class Cursor {
    public:
        // Called exactly size() times by the integrating loop.
        [[nodiscard]] double next() noexcept {
            if (owner_.is_dense()) return owner_.dense_[index_++];
            const auto& run=owner_.runs_[run_];
            if (++index_==run.end) ++run_;
            return run.jacobian;
        }

    private:
        friend class ElementJacobianSequence;
        explicit Cursor(const ElementJacobianSequence& owner) : owner_(owner) {}
        const ElementJacobianSequence& owner_;
        std::size_t index_{};
        std::size_t run_{};
    };

    [[nodiscard]] Cursor cursor() const noexcept {return Cursor(*this);}

private:
    struct Run { std::size_t end; double jacobian; };
    std::size_t expected_;
    std::size_t run_limit_;
    std::size_t size_{};
    std::vector<Run> runs_;
    std::vector<double> dense_;
};

} // namespace toxal::fem::detail
