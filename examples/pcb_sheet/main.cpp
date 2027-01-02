// Steady, through-thickness isothermal PCB screening model. SI exchange v1.
#include "toxal/linalg/conjugate_gradient.hpp"
#include "toxal/linalg/csr_goal_certificate.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using namespace toxal::linalg;
using Array = std::vector<double>;
void require(bool ok, const char* why) {
    if (!ok) throw std::invalid_argument(why);
}
struct Input {
    std::istream& in;
    std::string word{};

    void read() {
        require(bool(in >> std::setw(129) >> word), "missing token");
        require(word.size() <= 128, "token exceeds 128 bytes");
    }

    double number(double lo, double hi) {
        read();
        std::string_view text(word);
        if (text.front() == '+') {
            text.remove_prefix(1);
            require(!text.empty() && text.front() != '-', "invalid scalar sign");
        }
        double x{};
        const auto end = text.data() + text.size();
        const auto parsed = std::from_chars(text.data(), end, x);
        require(parsed.ec == std::errc{} && parsed.ptr == end && std::isfinite(x)
                && x >= lo && x <= hi, "invalid or out-of-range scalar");
        return x;
    }

    size_t count(size_t lo, size_t hi) {
        const double n = number(double(lo), double(hi));
        require(n == std::floor(n), "expected integer");
        // Guard against a nonintegral decimal rounding onto a binary64
        // integer. Preserve exact integer spellings such as 10.0e-1.
        if (n != 0 && word.find_first_of(".eE") != std::string::npos) {
            const auto e = word.find_first_of("eE");
            int scale = 0;
            if (e != std::string::npos) {
                const auto first = word.data() + e + 1;
                const auto end = word.data() + word.size();
                const auto exponent = std::from_chars(first + (*first == '+'), end, scale);
                // A nonzero count in range cannot need a larger shift
                // with a 128-byte token. Bound it before arithmetic.
                require(exponent.ec == std::errc{} && exponent.ptr == end
                        && scale >= -128 && scale <= 128, "invalid integer exponent");
            }
            auto digits = word.substr(0, e);
            const auto dot = digits.find('.');
            if (dot != std::string::npos) {
                scale -= static_cast<int>(digits.size() - dot - 1);
                digits.erase(dot, 1);
            }
            while (scale < 0 && !digits.empty() && digits.back() == '0') {
                digits.pop_back();
                ++scale;
            }
            require(scale >= 0, "expected exact integer");
        }
        return size_t(n);
    }

    void token(const char* expected) {
        read();
        require(word == expected, expected);
    }
};
struct Foil {double thickness,k,rho,alpha;};
struct Piece {size_t cell; double watts20,alpha;};
enum class Mode { Cached, Rebuild, Affine };

// For the represented symmetric Z-matrix B = A - diag(dP/dT), a positive
// w with Bw > 0 makes diag(w) B diag(w) strictly diagonally dominant.
// Damped Jacobi only proposes weights. The outward-rounded CSR certificate
// checks their validity *before* CG, including when local feedback exceeds
// the cell's own air sink but neighbouring cells remove enough heat.
void verify_feedback(const CsrMatrix& b) {
    const auto diagonal = b.diagonal();
    for (double d : diagonal)
        require(d > 0, "nonpositive affine thermal diagonal");
    Array w(b.rows(), 1.0);
    for (int sweep = 0; sweep <= 128; ++sweep) {
        const auto margin = b.multiply(w);
        if (*std::min_element(margin.begin(), margin.end()) > 0) {
            const Array zero(b.rows());
            const auto proof = certify_csr_goal(b, zero, zero, zero, zero, w);
            if (proof.status == GoalCertificateStatus::Certified) return;
        }
        if (sweep == 128) break;
        for (size_t i = 0; i < w.size(); ++i) {
            w[i] -= 0.5 * margin[i] / diagonal[i];
            require(std::isfinite(w[i]) && w[i] > 0, "affine weight outside range");
        }
    }
    throw std::runtime_error("affine thermal stability unverified");
}

void run(Input r, Mode mode) {
    r.token("PCB_SHEET_1");
    const double w=r.number(1e-4,2), h=r.number(1e-4,2);
    const auto nx=r.count(1,256), ny=r.count(1,256), n=nx*ny;
    const double dx=w/double(nx),dy=h/double(ny);
    const double air=r.number(0,150), sink=r.number(0.01,1e5)*dx*dy;
    r.token("CORE");
    const double thickness=r.number(1e-6,0.05), k=r.number(0.01,1e3);
    Array sheet(n,k*thickness), source(n), rise(n);
    std::vector<Foil> layers;
    std::vector<Piece> pieces;
    const auto cell=[&](double x,double y){
        return std::min(size_t(y/dy),ny-1)*nx+std::min(size_t(x/dx),nx-1);
    };
    const size_t nf=r.count(1,32);
    for(size_t i=0;i<nf;++i){
        r.token("FOIL");
        layers.push_back({r.number(1e-7,1e-3),r.number(0.1,1e3),
                          r.number(1e-9,1e-4),r.number(0,0.01)});
    }
    const size_t nt=r.count(0,50000);
    for(size_t i=0;i<nt;++i){
        r.token("TRACE");
        auto foil=layers[r.count(0,nf-1)];
        const double x=r.number(0,w),y=r.number(0,h);
        const double u=r.number(0,w)-x,v=r.number(0,h)-y;
        const double width=r.number(1e-7,0.1), current=r.number(0,1e3);
        const double length=std::hypot(u,v);
        require(length>0,"zero trace length");
        // Split at every grid crossing. Normalized parameter intervals
        // conserve the total line length, including oblique segments.
        Array cuts{0,1};
        auto split=[&](double start,double span,double pitch,size_t count) {
            if(span==0) return;
            for(size_t j=1;j<count;++j){
                double t=(double(j)*pitch-start)/span;
                if(t>0 && t<1) cuts.push_back(t);
            }
        };
        split(x,u,dx,nx); split(y,v,dy,ny);
        std::sort(cuts.begin(),cuts.end());
        for(size_t j=1;j<cuts.size();++j){
            double mid=(cuts[j-1]+cuts[j])*0.5;
            double len=(cuts[j]-cuts[j-1])*length;
            if(len==0) continue;
            size_t id=cell(x+u*mid,y+v*mid);
            sheet[id]+=foil.k*foil.thickness*width*len/(dx*dy);
            if(current>0){
                require(pieces.size()<2000000,"too many energized intervals");
                pieces.push_back({id,current*current*foil.rho*len/(width*foil.thickness),foil.alpha});
            }
        }
    }
    const size_t ns=r.count(0,50000);
    for(size_t i=0;i<ns;++i){
        r.token("POWER");
        const double x=r.number(0,w),y=r.number(0,h);
        source[cell(x,y)]+=r.number(0,1e4);
    }
    r.token("END");
    r.in >> std::ws;
    require(r.in.eof() && !r.in.bad(), "trailing input or read error");
    std::vector<Triplet> entries;
    entries.reserve(9*n);
    auto connect=[&](size_t a,size_t b,double aspect){
        double g=2*aspect/(1/sheet[a]+1/sheet[b]);
        entries.insert(entries.end(),{{a,a,g},{b,b,g},{a,b,-g},{b,a,-g}});
    };
    for(size_t i=0;i<n;++i){
        entries.push_back({i,i,sink});
        if(i%nx+1<nx) connect(i,i+1,dy/dx);
        if(i+nx<n) connect(i,i+nx,dx/dy);
    }
    auto matrix=CsrMatrix::from_triplets(n,n,entries);
    std::optional<CsrMatrix> coupled;
    if (mode == Mode::Affine) {
        // At zero rise load() below includes the ambient offset. Collect
        // slopes per cell before subtraction to avoid losing small pieces.
        Array slope(n);
        for (auto p : pieces) slope[p.cell] += p.watts20 * p.alpha;
        for (size_t i = 0; i < n; ++i)
            if (slope[i] > 0) entries.push_back({i, i, -slope[i]});
        coupled = CsrMatrix::from_triplets(n, n, entries);
        verify_feedback(*coupled);
    }
    const auto& system = coupled ? *coupled : matrix;
    CachedConjugateGradient cache;
    SolverOptions opts{4000,1e-11,1e-16,PreconditionerType::IncompleteCholesky0};
    auto load=[&](){
        auto rhs=source;
        for(auto p:pieces)
            rhs[p.cell]+=p.watts20*(1+p.alpha*(air+rise[p.cell]-20));
        return rhs;
    };
    const double component=std::accumulate(source.begin(),source.end(),0.);
    size_t iterations=0;
    Array history;
    const int max_steps = coupled ? 1 : 80;
    for(int step=0;step<max_steps;++step){
        auto rhs=load();
        // Warm starts shrink the initial residual. Scale the floor against the physical load.
        opts.absolute_tolerance=1e-16+1e-12*std::accumulate(rhs.begin(),rhs.end(),0.);
        auto result = mode == Mode::Cached ? cache.solve(system,rhs,opts,rise)
                                          : solve_conjugate_gradient(system,rhs,opts,rise);
        if(!result.converged) throw std::runtime_error(result.message+" at step "+std::to_string(step));
        iterations+=result.iterations;
        rise=std::move(result.solution);
        for(double t:rise) require(std::isfinite(t) && t>=-1e-7 && air+t<=300,"temperature outside model range");
        // Check the original unshifted operator with Joule heating
        // recomputed from the candidate temperatures in every mode.
        rhs=load();
        auto ax=matrix.multiply(rise);
        double residual=0;
        for(size_t i=0;i<n;++i) residual=std::hypot(residual,ax[i]-rhs[i]);
        history.push_back(residual);
        double power=std::accumulate(rhs.begin(),rhs.end(),0.);
        double imbalance=sink*std::accumulate(rise.begin(),rise.end(),0.)-power;
        if(residual>1e-15+power*1e-10 || std::abs(imbalance)>1e-13+power*1e-8) continue;
        std::cout<<std::setprecision(17)<<"{\"nx\":"<<nx<<",\"ny\":"<<ny
                 <<",\"width_m\":"<<w<<",\"height_m\":"<<h<<",\"ambient_C\":"<<air
                 <<",\"component_W\":"<<component<<",\"joule_W\":"<<power-component
                 <<",\"balance_W\":"<<imbalance<<",\"cg_iterations\":"<<iterations;
        auto emit=[](const char* key,const Array& a,double offset){
            std::cout<<",\""<<key<<"\":[";
            for(size_t i=0;i<a.size();++i) std::cout<<(i?",":"")<<a[i]+offset;
            std::cout<<"]";
        };
        emit("coupled_residual_W",history,0);
        emit("temperature_C",rise,air);
        std::cout<<"}\n";
        return;
    }
    throw std::runtime_error("electrothermal balance did not converge");
}
}
int main(int argc,char** argv) try {
    Mode mode = Mode::Cached;
    if (argc == 3 && std::string(argv[2]) == "--affine") mode = Mode::Affine;
    else if (argc == 3 && std::string(argv[2]) == "--rebuild") mode = Mode::Rebuild;
    else require(argc == 2, "usage: toxal-pcb FILE [--rebuild|--affine]");
    std::ifstream f(argv[1], std::ios::binary);
    require(bool(f),"cannot open exchange file");
    run({f},mode);
    return std::cout ? 0 : 1;
} catch(const std::exception& e) {
    std::cerr<<"PCB sheet: "<<e.what()<<"\n";
    return 1;
}
