#pragma once

#include "../linalg/cg_preconditioner.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::fvm::detail {

// Piecewise-constant Cartesian aggregates. Restriction is exactly the
// transpose of prolongation. Galerkin coarse operators retain all assembled
// boundary anchors and storage terms. Define both five- and seven-point
// variants with the same fixed linear inverse action for PCG.
template <std::size_t Dim>
class CartesianHeatMultigridN {
    static_assert(Dim==2 || Dim==3);
    using Index=std::array<std::size_t,Dim>;
    static constexpr auto centre=2*Dim;
    using Stencil=std::array<double,centre+1>;
    using SymmetricStencil=std::array<double,Dim+1>;
    struct Level {
        Index shape, stride;
        std::vector<Stencil> rows;
        std::vector<SymmetricStencil> symmetric_rows;
        std::vector<std::size_t> parent;
        std::vector<double> rhs, x;

        [[nodiscard]] std::size_t size() const {
            return symmetric_rows.empty()?rows.size():symmetric_rows.size();
        }
        [[nodiscard]] double diagonal(std::size_t i) const {
            return symmetric_rows.empty()?rows[i][centre]:symmetric_rows[i][Dim];
        }
        [[nodiscard]] double lower(std::size_t i,std::size_t d) const {
            return symmetric_rows.empty()?rows[i][2*d]:symmetric_rows[i][d];
        }
        [[nodiscard]] double upper(std::size_t i,std::size_t d) const {
            if (symmetric_rows.empty()) return rows[i][2*d+1];
            // An in-range linear index across an axis boundary starts a
            // new line whose missing lower face was initialized to zero.
            return i<size()-stride[d]?symmetric_rows[i+stride[d]][d]:0.;
        }

        [[nodiscard]] std::size_t coordinate(std::size_t i,std::size_t d) const {
            return (i/stride[d])%shape[d];
        }
        [[nodiscard]] std::size_t direction(std::size_t i,std::size_t j) const {
            if (i==j) return centre;
            for (std::size_t d=0;d<Dim;++d) {
                if (i>j && i-j==stride[d] && coordinate(i,d)>0) return 2*d;
                if (j>i && j-i==stride[d] && coordinate(i,d)+1<shape[d]) return 2*d+1;
            }
            throw std::invalid_argument("Not a Cartesian nearest-neighbor stencil.");
        }
    };

    static Level empty_level(Index shape,bool compact=false) {
        Index stride{};
        std::size_t n=1;
        for (std::size_t d=0;d<Dim;++d) {
            if (shape[d]==0 || shape[d]>std::numeric_limits<std::size_t>::max()/n)
                throw std::invalid_argument("Invalid Cartesian multigrid dimensions.");
            stride[d]=n;
            n*=shape[d];
        }
        return {shape,stride,std::vector<Stencil>(compact?0:n),
                std::vector<SymmetricStencil>(compact?n:0),{},{},{}};
    }

public:
    CartesianHeatMultigridN(const linalg::CsrMatrix& a,Index shape) {
        std::size_t n=a.rows();
        for (auto d:shape) {
            if (d==0 || n%d!=0) throw std::invalid_argument("Invalid Cartesian multigrid dimensions.");
            n/=d;
        }
        if (n!=1 || a.columns()!=a.rows())
            throw std::invalid_argument("Invalid Cartesian multigrid dimensions.");
        auto fine=empty_level(shape,Dim==3);
        std::size_t lower_nonzero=0, upper_nonzero=0;
        a.for_each_nonzero([&](std::size_t i,std::size_t j,double value) {
            const auto d=fine.direction(i,j);
            if constexpr (Dim==3) {
                if (d==centre) fine.symmetric_rows[i][Dim]=value;
                else if (d%2==0) {
                    fine.symmetric_rows[i][d/2]=value;
                    if (value!=0.) ++lower_nonzero;
                }
            } else {
                fine.rows[i][d]=value;
            }
        });
        if constexpr (Dim==3) {
            a.for_each_nonzero([&](std::size_t i,std::size_t j,double value) {
                if (j<=i) return;
                const auto d=fine.direction(i,j)/2;
                if (value!=fine.symmetric_rows[j][d])
                    throw std::invalid_argument("3D Cartesian multigrid requires exact fine-grid symmetry.");
                if (value!=0.) ++upper_nonzero;
            });
            if (upper_nonzero!=lower_nonzero)
                throw std::invalid_argument("3D Cartesian multigrid is missing a transposed edge.");
        }
        levels_.push_back(std::move(fine));
        while (levels_.back().size()>1) {
            auto& l=levels_.back();
            Index coarse_shape;
            for (std::size_t d=0;d<Dim;++d)
                coarse_shape[d]=l.shape[d]/2+l.shape[d]%2;
            auto c=empty_level(coarse_shape);
            c.rhs.resize(c.rows.size());
            c.x.resize(c.rows.size());
            l.parent.resize(l.size());
            for (std::size_t i=0;i<l.size();++i) {
                std::size_t parent=0;
                for (std::size_t d=0;d<Dim;++d)
                    parent+=l.coordinate(i,d)/2*c.stride[d];
                l.parent[i]=parent;
            }
            std::vector<std::array<long double,centre+1>> sums(c.rows.size());
            for (std::size_t i=0;i<l.size();++i) {
                const auto ci=l.parent[i];
                auto& sum=sums[ci];
                sum[centre]+=l.diagonal(i);
                const auto add=[&](std::size_t v,std::size_t j,double value) {
                    const auto cj=l.parent[j];
                    // A fine edge either collapses into the diagonal or
                    // preserves its direction between neighboring aggregates.
                    sum[ci==cj ? centre : v]+=value;
                };
                for (std::size_t d=0;d<Dim;++d) {
                    if (const auto value=l.lower(i,d);value!=0) add(2*d,i-l.stride[d],value);
                    if (const auto value=l.upper(i,d);value!=0) add(2*d+1,i+l.stride[d],value);
                }
            }
            for (std::size_t i=0;i<c.rows.size();++i)
                for (std::size_t d=0;d<=centre;++d)
                    c.rows[i][d]=static_cast<double>(sums[i][d]);
            levels_.push_back(std::move(c));
        }
        const auto check=[](const auto& rows) {
            for (const auto& row:rows) {
                if (!(row.back()>0) || !std::all_of(row.begin(),row.end(),
                    [](double v){return std::isfinite(v);}))
                    throw std::range_error("Cartesian multigrid operator outside numeric resolution.");
            }
        };
        for (const auto& l:levels_) {
            check(l.rows);
            check(l.symmetric_rows);
        }
    }

    [[nodiscard]] linalg::detail::CgInverseAction action() {
        return {this,[](void* self,std::span<const double> r,std::span<double> z) {
            static_cast<CartesianHeatMultigridN*>(self)->cycle(0,r,z);
        }};
    }

private:
    void cycle(std::size_t index,std::span<const double> rhs,std::span<double> x) {
        const auto& l=levels_[index];
        if constexpr (Dim==3) {
            if (!l.symmetric_rows.empty()) {
                cycle_rows<true>(index,l.symmetric_rows,rhs,x);
                return;
            }
        }
        cycle_rows<false>(index,l.rows,rhs,x);
    }

    // Choose the row layout once per level. The sweeps are hot: each access
    // previously retested the layout, including both neighbors in every axis.
    template <bool Compact, typename Row>
    void cycle_rows(std::size_t index,const std::vector<Row>& rows,
                    std::span<const double> rhs,std::span<double> x) {
        const auto& l=levels_[index];
        const auto diagonal=[&](std::size_t i) { return rows[i].back(); };
        const auto lower=[&](std::size_t i,std::size_t d) {
            if constexpr (Compact) return rows[i][d];
            else return rows[i][2*d];
        };
        const auto upper=[&](std::size_t i,std::size_t d) {
            if constexpr (Compact) {
                // A step across a grid-line boundary encounters a zero lower
                // face at the start of the next line.
                return i<rows.size()-l.stride[d] ? rows[i+l.stride[d]][d] : 0.;
            } else return rows[i][2*d+1];
        };
        if (rows.size()==1) {
            x[0]=rhs[0]/diagonal(0);
            return;
        }
        // Forward sweep from zero; upper entries may contain old scratch.
        for (std::size_t i=0;i<x.size();++i) {
            double r=rhs[i];
            for (std::size_t d=0;d<Dim;++d)
                if (const auto value=lower(i,d);value!=0) r-=value*x[i-l.stride[d]];
            x[i]=r/diagonal(i);
        }
        const auto off=[&](std::size_t i,double r) {
            for (std::size_t d=0;d<Dim;++d) {
                if (const auto value=lower(i,d);value!=0) r-=value*x[i-l.stride[d]];
                if (const auto value=upper(i,d);value!=0) r-=value*x[i+l.stride[d]];
            }
            return r;
        };
        auto& c=levels_[index+1];
        std::fill(c.rhs.begin(),c.rhs.end(),0.);
        for (std::size_t i=0;i<x.size();++i)
            c.rhs[l.parent[i]]+=off(i,rhs[i]-diagonal(i)*x[i]);
        cycle(index+1,c.rhs,c.x);
        for (std::size_t i=0;i<x.size();++i)
            x[i]+=c.x[l.parent[i]];
        // Transpose post-sweep preserves symmetry of the PCG inverse action.
        for (std::size_t i=x.size();i-- > 0;)
            x[i]=off(i,rhs[i])/diagonal(i);
    }

    std::vector<Level> levels_;
};

using CartesianHeatMultigrid=CartesianHeatMultigridN<2>;

} // namespace toxal::fvm::detail
