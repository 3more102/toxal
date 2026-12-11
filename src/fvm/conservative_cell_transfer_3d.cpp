#include "toxal/fvm/conservative_cell_transfer_3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace toxal::fvm {
namespace {
struct Overlap {
    std::size_t source;
    long double fraction;
};

struct AxisTransfer {
    std::vector<std::size_t> offsets{0};
    std::vector<Overlap> overlaps;
};

std::size_t checked_cell_count(const CartesianCellFaces3D& faces) {
    std::size_t cells=1;
    for (const auto& axis:faces) {
        if (axis.size()<2 || !std::isfinite(axis.front()) ||
            !std::isfinite(axis.back()) || !std::isfinite(axis.back()-axis.front()))
            throw std::invalid_argument("cell transfer requires a finite axis extent");
        for (std::size_t i=1;i<axis.size();++i)
            if (!std::isfinite(axis[i]) || !(axis[i]>axis[i-1]))
                throw std::invalid_argument("cell transfer faces must strictly increase");
        const auto n=axis.size()-1;
        if (cells>std::numeric_limits<std::size_t>::max()/n)
            throw std::invalid_argument("cell transfer grid size overflows");
        cells*=n;
    }
    return cells;
}

AxisTransfer build_axis(const std::vector<double>& src, const std::vector<double>& dst) {
    AxisTransfer result;
    result.offsets.reserve(dst.size());
    std::size_t s=0;
    for (std::size_t d=0;d+1<dst.size();++d) {
        const auto width=static_cast<long double>(dst[d+1])-dst[d];
        while (s+1<src.size() && src[s]<dst[d+1]) {
            const auto left=std::max(src[s],dst[d]);
            const auto right=std::min(src[s+1],dst[d+1]);
            if (right>left)
                result.overlaps.push_back({s,(static_cast<long double>(right)-left)/width});
            if (src[s+1]>dst[d+1]) break;
            ++s;
        }
        result.offsets.push_back(result.overlaps.size());
    }
    return result;
}
} // namespace

std::vector<double> transfer_cell_averages_3d(const CartesianCellFaces3D& source_faces,
    const CartesianCellFaces3D& destination_faces, std::span<const double> values) {
    const auto src_count=checked_cell_count(source_faces);
    const auto dst_count=checked_cell_count(destination_faces);
    if (values.size()!=src_count)
        throw std::invalid_argument("cell transfer source field size does not match grid");
    for (std::size_t axis=0;axis<3;++axis)
        if (source_faces[axis].front()!=destination_faces[axis].front() ||
            source_faces[axis].back()!=destination_faces[axis].back())
            throw std::invalid_argument("cell transfer requires identical domain bounds");
    double lower=values.front(), upper=lower;
    for (double v:values) {
        if (!std::isfinite(v))
            throw std::invalid_argument("cell transfer source field must be finite");
        lower=std::min(lower,v);
        upper=std::max(upper,v);
    }
    const auto x=build_axis(source_faces[0],destination_faces[0]);
    const auto y=build_axis(source_faces[1],destination_faces[1]);
    const auto z=build_axis(source_faces[2],destination_faces[2]);
    const auto snx=source_faces[0].size()-1, sny=source_faces[1].size()-1;
    std::vector<double> result(dst_count);
    std::size_t out=0;
    for (std::size_t k=0;k+1<z.offsets.size();++k)
        for (std::size_t j=0;j+1<y.offsets.size();++j)
            for (std::size_t i=0;i+1<x.offsets.size();++i) {
                long double sum=0;
                for (auto a=z.offsets[k];a<z.offsets[k+1];++a)
                    for (auto b=y.offsets[j];b<y.offsets[j+1];++b) {
                        const auto base=snx*(y.overlaps[b].source+sny*z.overlaps[a].source);
                        const auto yz=y.overlaps[b].fraction*z.overlaps[a].fraction;
                        for (auto c=x.offsets[i];c<x.offsets[i+1];++c)
                            sum+=yz*x.overlaps[c].fraction*values[base+x.overlaps[c].source];
                    }
                // A weighted average cannot exceed the source range. Clamp
                // before conversion to remove any roundoff at the extrema.
                result[out++]=static_cast<double>(std::clamp(sum,
                    static_cast<long double>(lower),static_cast<long double>(upper)));
            }
    return result;
}
} // namespace toxal::fvm
