#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <iterator>
#include <limits>
#include <locale>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <string_view>
#include <vector>

namespace toxal::model {
namespace {
struct Sample {
    double t, c;
    fem::SymmetricTensor3D k;
};
using Table = std::vector<Sample>;

constexpr std::string_view header = "TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)";
constexpr std::size_t max_rows = 4096;
constexpr std::size_t grouped_min_crossings = 16;

// Positive convex capacity mean. The usual lerp both rounds the weight to
// 0/1 at extreme spans and can cancel a tiny surviving contribution when
// the endpoints have very different magnitudes. Keep the original arithmetic
// when its output is comparable to the largest capacity (absolute rounding
// errors are then small relative to the output). Otherwise form both
// weighted products in mantissa/exponent representation, combine them
// before scaling into the original units, and never form 1-w.
double weighted_capacity(double a,double b,double left_width,double right_width,double total) {
    if(left_width==0 || a==b) return b;
    if(right_width==0) return a;
    const auto maximum=std::max(a,b),minimum=std::min(a,b);
    const double ordinary=std::lerp(a,b,right_width/total);
    // The old result is retained for well-scaled means, including ordinary
    // thermal material tables. The 1/8 threshold is a conservative numerical
    // heuristic, not an interval-arithmetic error certificate.
    if(ordinary>=maximum*0.125)return ordinary;
    int ea,eb,el,er,et;
    const double ma=std::frexp(a,&ea),mb=std::frexp(b,&eb);
    const double ml=std::frexp(left_width,&el),mr=std::frexp(right_width,&er);
    const double mt=std::frexp(total,&et);
    const int e=std::max(ea+el,eb+er);
    const double scaled=std::scalbn(ma*ml,ea+el-e)+std::scalbn(mb*mr,eb+er-e);
    // Rounding near the extrema may overshoot by an ulp or produce infinity
    // at the largest finite double; the mathematical result is convex.
    return std::clamp(std::scalbn(scaled/mt,e-et),minimum,maximum);
}

// Each level stores means over aligned dyadic ranges of complete segments.
// Store averages, not cumulative integrals: the latter can overflow even
// when every capacity and the desired normalized secant are finite.
using BlockMeans = std::vector<std::vector<double>>;
BlockMeans make_block_means(const Table& table) {
    BlockMeans blocks(1);
    for (std::size_t i=1;i<table.size();++i)
        blocks[0].push_back(std::midpoint(table[i-1].c,table[i].c));
    for (std::size_t width=2;width<table.size();width*=2) {
        auto& next=blocks.emplace_back();
        const auto& old=blocks[blocks.size()-2];
        for (std::size_t i=0;i+width<table.size();i+=width) {
            const auto left=table[i+width/2].t-table[i].t;
            const auto right=table[i+width].t-table[i+width/2].t;
            next.push_back(weighted_capacity(old[2*(i/width)],old[2*(i/width)+1],
                                             left,right,table[i+width].t-table[i].t));
        }
    }
    return blocks;
}


std::string_view remove_cr(std::string_view s) {
    if (!s.empty() && s.back() == '\r') s.remove_suffix(1);
    return s;
}

void check_temperature(const Table& table, double t) {
    if (!std::isfinite(t) || t < table.front().t || t > table.back().t) {
        throw std::invalid_argument("Temperature outside the tabulated material range.");
    }
}

auto upper(const Table& table, double t) {
    return std::upper_bound(table.begin(), table.end(), t,
                            [](double v, const Sample& s) { return v < s.t; });
}

Sample sample(const Table& table, double t) {
    check_temperature(table, t);
    const auto b = upper(table, t);
    const auto& a = *std::prev(b);
    if (b == table.end() || a.t == t) return a;
    const double w = (t - a.t) / (b->t - a.t);
    return {t, weighted_capacity(a.c,b->c,b->t-t,t-a.t,b->t-a.t),
        {std::lerp(a.k.xx, b->k.xx, w), std::lerp(a.k.yy, b->k.yy, w),
         std::lerp(a.k.zz, b->k.zz, w), std::lerp(a.k.xy, b->k.xy, w),
         std::lerp(a.k.xz, b->k.xz, w), std::lerp(a.k.yz, b->k.yz, w)}};
}

double capacity_at(const Table& table, Table::const_iterator right, double t) {
    const auto& left = *std::prev(right);
    if (right == table.end() || left.t == t) return left.c;
    return weighted_capacity(left.c,right->c,right->t-t,t-left.t,right->t-left.t);
}

template<bool Grouped>
double secant(const Table& table, double a, double b, const BlockMeans* blocks) {
    check_temperature(table, a);
    check_temperature(table, b);
    if (a > b) std::swap(a, b);
    auto next = upper(table, a);
    double previous = a, previous_capacity = capacity_at(table, next, a);
    if (a == b) return previous_capacity;
    double average = previous_capacity;
    const auto append_average = [&](double right, double mean) {
        // A normalized weighted average avoids H(b)-H(a) subtraction and
        // possible overflow of capacity times interval length.
        average = weighted_capacity(average,mean,previous-a,right-previous,right-a);
        previous = right;
    };
    const auto append = [&](double right, double capacity) {
        append_average(right,std::midpoint(previous_capacity, capacity));
        previous_capacity = capacity;
    };
    using difference_type = Table::difference_type;
    if constexpr (Grouped) {
        if (table.end()-next >= static_cast<difference_type>(grouped_min_crossings) &&
            next[grouped_min_crossings-1].t < b) {
            const auto end=upper(table,b);
            const auto last=std::prev(end);
            append(next->t,next->c);
            auto i=static_cast<std::size_t>(next-table.begin());
            const auto stop=static_cast<std::size_t>(last-table.begin());
            while (i<stop) {
                const auto level=std::min(std::bit_width(stop-i)-1,
                                          std::countr_zero(i));
                const auto width=std::size_t{1}<<level;
                append_average(table[i+width].t,(*blocks)[level][i/width]);
                i+=width;
            }
            if (last->t<b)
                append_average(b,std::midpoint(last->c,capacity_at(table,end,b)));
            return average;
        }
    }
    for (; next != table.end() && next->t < b; ++next) {
        append(next->t, next->c);
    }
    if (next != table.end() && next->t == b) {
        append(b, next->c);
    } else {
        append(b, capacity_at(table, next, b));
    }
    return average;
}
std::optional<fem::NonlinearHeatMaterial3D::CellTemperatures> affine_secants(
    const Table& table,const fem::NonlinearHeatMaterial3D::CellTemperatures& old,
    const fem::NonlinearHeatMaterial3D::CellTemperatures& iterate
) {
    const auto finite=[](double t) { return std::isfinite(t); };
    if (!std::ranges::all_of(old,finite) || !std::ranges::all_of(iterate,finite))
        return std::nullopt;
    const auto [old_low,old_high]=std::ranges::minmax(old);
    const auto [new_low,new_high]=std::ranges::minmax(iterate);
    const auto low=std::min(old_low,new_low),high=std::max(old_high,new_high);
    const auto right=upper(table,low);
    if (right==table.begin() || right==table.end()) return std::nullopt;
    const auto left=std::prev(right);
    // P1 temperatures are convex combinations of nodal endpoints. A
    // conservative interior margin sends knot-adjacent values to Gauss5.
    const auto margin=(16*std::numeric_limits<double>::epsilon())*right->t;
    if (!(low>std::max(left->t+margin,std::nextafter(left->t,right->t)) &&
          high<std::min(right->t-margin,std::nextafter(right->t,left->t))))
        return std::nullopt;
    fem::NonlinearHeatMaterial3D::CellTemperatures c{};
    for (std::size_t j=0;j<c.size();++j) {
        // On this interval, the enthalpy secant is the mean of C(T0)
        // and C(T1), hence affine in both temperatures and in x.
        c[j]=std::midpoint(capacity_at(table,right,old[j]),capacity_at(table,right,iterate[j]));
    }
    return c;
}
std::shared_ptr<const Table> read_table(std::istream& input) {
    char buffer[512];
    if (!input.getline(buffer, sizeof buffer) ||
        remove_cr(std::string_view(buffer, static_cast<std::size_t>(input.gcount()) - !input.eof())) != header) {
        throw std::invalid_argument("Invalid thermal material version or SI units header.");
    }

    auto table = std::make_shared<Table>();
    while (input.getline(buffer, sizeof buffer)) {
        const auto bytes = static_cast<std::size_t>(input.gcount()) - !input.eof();
        const auto row = remove_cr(std::string_view(buffer, bytes));
        if (row.find_first_not_of(" \t") == std::string_view::npos) continue;
        if (table->size() == max_rows) throw std::invalid_argument("Too many thermal material rows.");
        std::istringstream values{std::string(row)};
        values.imbue(std::locale::classic());
        Sample s{};
        if (!(values >> s.t >> s.c >> s.k.xx >> s.k.yy >> s.k.zz
                     >> s.k.xy >> s.k.xz >> s.k.yz) ||
            !(values >> std::ws).eof() || !std::isfinite(s.t) || s.t <= 0.0 ||
            !std::isfinite(s.c) || s.c <= 0.0 || (!table->empty() && s.t <= table->back().t)) {
            throw std::invalid_argument("Invalid thermal material row or temperature ordering.");
        }
        fem::validate_symmetric_tensor_3d(s.k);
        table->push_back(s);
    }
    if (!input.eof() || input.bad() || table->size() < 2) {
        throw std::invalid_argument("Incomplete or unreadable thermal material table.");
    }

    return table;
}

fem::NonlinearHeatMaterial3D make_material(std::shared_ptr<const Table> data,bool grouped) {
    const auto conductivity=[data](double t) { return sample(*data,t).k; };
    const auto certify=[data](const auto& a,const auto& b) { return affine_secants(*data,a,b); };
    if (grouped && data->size()>grouped_min_crossings) {
        const auto blocks=std::make_shared<const BlockMeans>(make_block_means(*data));
        return { conductivity,
            [data,blocks](double a,double b) { return secant<true>(*data,a,b,blocks.get()); },certify };
    }
    return { conductivity,[data](double a,double b) { return secant<false>(*data,a,b,nullptr); },certify };
}
// Halve only after a direct finite subtraction would overflow. For finite
// nonoverflowing differences (including subnormals) the ordinary ratio
// avoids losing tiny values. Positive temperature knots ensure finite width.
double slope(double a,double b,double width) {
    const double difference=b-a;
    const double result=std::isfinite(difference)
        ? difference/width : (b*0.5-a*0.5)/(width*0.5);
    if (!std::isfinite(result))
        throw std::overflow_error("Thermal material sensitivity exceeds finite range.");
    return result;
}
ThermalMaterialDerivative3D derivative(const Sample& a,const Sample& b) {
    const double width=b.t-a.t;
    const auto d=[width](double left,double right){return slope(left,right,width);};
    return {d(a.c,b.c),{d(a.k.xx,b.k.xx),d(a.k.yy,b.k.yy),d(a.k.zz,b.k.zz),
                        d(a.k.xy,b.k.xy),d(a.k.xz,b.k.xz),d(a.k.yz,b.k.yz)}};
}
ThermalMaterialPointSensitivity3D point_sensitivity(const Table& table,double t) {
    const auto value=sample(table,t);
    const auto right=upper(table,t);
    const auto left=std::prev(right);
    ThermalMaterialPointSensitivity3D result{value.c,value.k,{},{}};
    if (t==left->t) {
        if (left!=table.begin())result.below=derivative(*std::prev(left),*left);
        if (right!=table.end())result.above=derivative(*left,*right);
    } else {
        result.below=derivative(*left,*right);
        result.above=result.below;
    }
    return result;
}
} // namespace

fem::NonlinearHeatMaterial3D read_tabulated_thermal_material_3d(std::istream& input) {
    return make_material(read_table(input),false);
}

fem::NonlinearHeatMaterial3D read_tabulated_thermal_material_3d_grouped(std::istream& input) {
    return make_material(read_table(input),true);
}
TabulatedThermalMaterialSensitivity3D
read_tabulated_thermal_material_3d_with_sensitivity(std::istream& input,bool grouped) {
    const auto data=read_table(input);
    return {make_material(data,grouped),[data](double t){return point_sensitivity(*data,t);}};
}
} // namespace toxal::model
