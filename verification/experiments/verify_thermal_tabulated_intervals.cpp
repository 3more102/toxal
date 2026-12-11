#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {
constexpr std::size_t samples=1024;
struct Node { double t; double c; };
using Interval=std::pair<double,double>;
constexpr std::array names{"same_cell","short_span","full_span","knot_neighbors","medium_span"};

struct Generator {
    std::uint64_t state=0x93e39b56cae17f27ULL;
    auto next() {
        state^=state<<13;
        state^=state>>7;
        state^=state<<17;
        return state;
    }
};

void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

long double reference(const std::vector<Node>& nodes, double low,double high) {
    if (low>high) std::swap(low,high);
    const long double lo=low,hi=high;
    long double result=0.;
    // Independently clip every segment, without lookups or a running mean.
    // The midpoint rule is exact on each linear subinterval. Normalising each
    // overlap before summing avoids H(high)-H(low) cancellation.
    for (std::size_t i=1;i<nodes.size();++i) {
        const auto& a=nodes[i-1];
        const auto& b=nodes[i];
        const long double l=std::max(lo,static_cast<long double>(a.t));
        const long double r=std::min(hi,static_cast<long double>(b.t));
        if (r<l || (r==l && hi!=lo)) continue;
        const long double w=((l-a.t)+(r-a.t))/(2.L*(b.t-a.t));
        const long double c=(1.L-w)*a.c+w*b.c;
        if (lo==hi) return c;
        result+=((r-l)/(hi-lo))*c;
    }
    return result;
}

auto table(std::size_t n, bool grouped, bool extreme=false) {
    std::vector<Node> nodes;
    nodes.reserve(n);
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text<<std::setprecision(17)<<"TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
    double t=250.;
    for (std::size_t i=0;i<n;++i) {
        // Nonuniform dyadic interval sizes and strongly nonmonotonic
        // positive capacities. Conductivity is nontrivial and SPD.
        t+=static_cast<double>(1+((i*23+11)%31))/32.;
        const auto c=static_cast<double>(3+((i*92821+191)%997)*((i%5)==0?1001U:11U));
        const auto temperature=extreme ? t*1e296 : t;
        const auto capacity=extreme ? c*1e296 : c;
        nodes.push_back({temperature,capacity});
        text<<temperature<<' '<<capacity<<' '<<4+i%13<<' '<<8+i%7<<' '<<12+i%5<<" 0.75 -0.5 0.25\n";
    }
    std::istringstream input(text.str());
    auto law=grouped ? toxal::model::read_tabulated_thermal_material_3d_grouped(input)
                     : toxal::model::read_tabulated_thermal_material_3d(input);
    return std::pair{std::move(nodes),std::move(law)};
}

auto make_intervals(const std::vector<Node>& nodes, std::size_t profile) {
    Generator g;
    std::vector<Interval> intervals;
    intervals.reserve(samples);
    const auto cells=nodes.size()-1;
    auto inside=[&](std::size_t i) {
        const auto fraction=static_cast<double>(1+g.next()%1023)/1024.;
        return nodes[i].t+fraction*(nodes[i+1].t-nodes[i].t);
    };
    for (std::size_t j=0;j<samples;++j) {
        auto i=static_cast<std::size_t>(g.next()%cells);
        double a{},b{};
        if (profile==0) {
            a=inside(i); b=inside(i);
        } else if (profile==1) {
            a=inside(i); b=inside(std::min(cells-1,i+1+static_cast<std::size_t>(g.next()%7)));
        } else if (profile==2) {
            i%=std::max<std::size_t>(1,cells/8);
            const auto k=cells-1-static_cast<std::size_t>(g.next()%std::max<std::size_t>(1,cells/8));
            a=inside(i); b=inside(k);
            if (j==0) { a=nodes.front().t; b=nodes.back().t; }
        } else if (profile==4) {
            i%=std::max<std::size_t>(1,cells-49);
            a=inside(i);
            b=inside(std::min(cells-1,i+16+static_cast<std::size_t>(g.next()%32)));
        } else {
            const auto k=1+i%(cells-1);
            const double knot=nodes[k].t;
            a=std::nextafter(knot,nodes[k-1].t);
            b=std::nextafter(knot,nodes[k+1].t);
            if (j%4==0) { a=knot; b=knot; }
            if (j%4==1) b=knot;
            if (j==0) { a=nodes.front().t; b=a; }
            if (j==4) { a=nodes.back().t; b=a; }
        }
        if (j%2) std::swap(a,b);
        intervals.emplace_back(a,b);
    }
    return intervals;
}

template<class F>
bool rejected(F f) {
    try { static_cast<void>(f()); }
    catch (const std::invalid_argument&) { return true; }
    return false;
}
}

int main(int argc,char** argv) try {
    std::size_t n=4096;
    if (argc>1) {
        const std::string_view arg=argv[1];
        const auto r=std::from_chars(arg.data(),arg.data()+arg.size(),n);
        require(r.ec==std::errc{} && r.ptr==arg.data()+arg.size() && n>=3 && n<=4096,
                "Node count must be in [3,4096]");
    }
    const auto mode=argc==3 ? std::string_view(argv[2]) : std::string_view{};
    const bool compare=mode=="--compare-grouped";
    const bool grouped=compare || mode=="--benchmark-grouped";
    const bool benchmark=mode=="--benchmark" || mode=="--benchmark-grouped" || mode=="--benchmark-sequential";
    const bool extended=grouped || mode=="--benchmark-sequential";
    require(argc<=2 || benchmark || compare,
            "Usage: toxal_thermal_tabulated_intervals [rows [--benchmark|--benchmark-sequential|"
            "--benchmark-grouped|--compare-grouped]]");
    const auto [nodes,law]=table(n,grouped);
    if (compare) {
        const auto [limits,extreme]=table(n,true,true);
        const auto a=limits.front().t,b=limits.back().t;
        const auto value=extreme.enthalpy_secant(a,b);
        const auto expected=reference(limits,a,b);
        require(std::isfinite(value) && std::abs(value-expected)/expected<3e-12L &&
                extreme.enthalpy_secant(b,a)==value,
                "Grouped average overflowed or lost accuracy on an extreme interval");
    }
    const auto sequential=compare ? table(n,false).second : law;
    const auto& cap=law.enthalpy_secant;
    const auto below=std::nextafter(nodes.front().t,0.);
    const auto above=std::nextafter(nodes.back().t,std::numeric_limits<double>::infinity());
    require(rejected([&]{return cap(nodes.front().t,below);}) &&
            rejected([&]{return cap(above,nodes.back().t);}) &&
            rejected([&]{return cap(std::numeric_limits<double>::infinity(),nodes.back().t);}),
            "Material accepted an invalid endpoint");
    std::cout<<std::setprecision(13);
    for (std::size_t kind=0;kind<(extended?names.size():names.size()-1);++kind) {
        const auto intervals=make_intervals(nodes,kind);
        auto worst=0.L;
        std::uint64_t digest=14695981039346656037ULL;
        for (const auto& [a,b]:intervals) {
            const auto measured=cap(a,b);
            const auto expected=reference(nodes,a,b);
            require(std::isfinite(measured) && measured>0. && expected>0. &&
                    cap(b,a)==measured,"Material secant lost positivity or symmetry");
            if (compare && (kind==0 || kind==1 || kind==3))
                require(sequential.enthalpy_secant(a,b)==measured,"Grouped secant changed a short interval");
            worst=std::max(worst,std::abs(measured-expected)/expected);
            digest=(digest^std::bit_cast<std::uint64_t>(measured))*1099511628211ULL;
        }
        require(worst<=3e-12L,"Material secant exceeded the independent relative limit");
        std::cout<<n<<','<<names[kind]<<','<<samples<<','<<worst<<','<<digest<<'\n';
        if (!benchmark) continue;
        // Equal work for old/current linked material, but different call
        // counts between classes so full-span tests remain bounded.
        const std::size_t repeat=kind==2 ? 16 : 256;
        double checksum=0.;
        const auto begin=std::chrono::steady_clock::now();
        for (std::size_t pass=0;pass<repeat;++pass)
            for (const auto& [a,b]:intervals)
                checksum+=cap(a,b);
        const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        require(std::isfinite(checksum) && checksum>0.,"Invalid benchmark accumulator");
        std::cerr<<std::setprecision(13)<<n<<','<<names[kind]<<','<<repeat*samples
                 <<','<<seconds<<','<<checksum<<'\n';
    }
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
