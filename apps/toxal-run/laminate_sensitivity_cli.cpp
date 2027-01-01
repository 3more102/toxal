#include "laminate_sensitivity_cli.hpp"
#include "toxal/physics/anisotropic_laminate_energy_sensitivity.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>
namespace toxal::runner {
namespace {
namespace fs=std::filesystem;
using namespace toxal::physics;
constexpr std::size_t size_limit=64U*1024U,phase_limit=256;
struct Project {
    unsigned normal{};
    StaticLaminateVector gradient{};
    std::vector<StaticLaminatePhase> phases;
};
std::vector<std::string_view> words(std::string_view line){
    std::vector<std::string_view> result;
    while(!line.empty()){
        const auto i=line.find_first_not_of(" \t");
        if(i==std::string_view::npos)break;
        line.remove_prefix(i);
        const auto j=line.find_first_of(" \t");
        if(j==std::string_view::npos){result.push_back(line);break;}
        result.push_back(line.substr(0,j));line.remove_prefix(j);
    }
    return result;
}
double finite(std::string_view input){
    double v{};
    const auto r=std::from_chars(input.data(),input.data()+input.size(),v);
    if(r.ec!=std::errc{}||r.ptr!=input.data()+input.size()||!std::isfinite(v))
        throw std::invalid_argument("Laminate values must be finite decimal numbers.");
    return v==0.?0.:v;
}
[[noreturn]] void grammar(std::size_t line,std::string_view expected){
    throw std::invalid_argument("Laminate line "+std::to_string(line)+": expected "+std::string(expected)+".");
}
Project read(const fs::path& path){
    if(!fs::is_regular_file(path))throw std::invalid_argument("Laminate input must be a regular file.");
    if(fs::file_size(path)>size_limit)throw std::invalid_argument("Laminate input exceeds 64 KiB.");
    std::ifstream f(path,std::ios::binary);
    if(!f)throw std::runtime_error("Could not open laminate input.");
    // Bounded read detects growth after stat and rejects truncation/failure.
    std::string content(size_limit+1U,'\0');
    f.read(content.data(),static_cast<std::streamsize>(content.size()));
    const auto count=f.gcount();
    if(count<0||f.bad())throw std::runtime_error("Could not read laminate input.");
    if(static_cast<std::size_t>(count)>size_limit)throw std::invalid_argument("Laminate input exceeds 64 KiB.");
    if(!f.eof())throw std::runtime_error("Could not read complete laminate input.");
    content.resize(static_cast<std::size_t>(count));
    // Only portable ASCII grammar; UTF-8 filesystem paths remain supported.
    for(unsigned char c:content)
        if((c<32U&&c!='\t'&&c!='\r'&&c!='\n')||c>=127U)
            throw std::invalid_argument("Laminate project must contain ASCII text and LF/CRLF.");
    Project p;std::size_t line=0,stage=0;
    std::string_view rest=content;
    while(!rest.empty()){
        ++line;
        auto nl=rest.find('\n');auto l=rest.substr(0,nl);
        if(nl==std::string_view::npos)rest={};else rest.remove_prefix(nl+1U);
        if(!l.empty()&&l.back()=='\r'){if(nl==std::string_view::npos)grammar(line,"LF or CRLF line ending");l.remove_suffix(1);}
        if(l.find('\r')!=std::string_view::npos)grammar(line,"LF or CRLF line ending");
        auto t=words(l);
        if(t.empty()||t.front().starts_with('#'))continue;
        switch(stage){
        case 0:
            if(t.size()!=2||t[0]!="TOXAL_LAMINATE"||t[1]!="1")grammar(line,"TOXAL_LAMINATE 1");
            break;
        case 1:
            if(t.size()!=2||t[0]!="units"||t[1]!="thermal_si")grammar(line,"units thermal_si");
            break;
        case 2:
            if(t.size()!=2||t[0]!="normal"||(t[1]!="x"&&t[1]!="y"&&t[1]!="z"))grammar(line,"normal x, y or z");
            p.normal=static_cast<unsigned>(t[1][0]-'x');
            break;
        case 3:
            if(t.size()!=4||t[0]!="gradient")grammar(line,"gradient GX GY GZ");
            for(std::size_t i=0;i<3;++i)p.gradient[i]=finite(t[i+1]);
            break;
        default:
            if(t.size()!=8||t[0]!="phase")grammar(line,"phase WEIGHT KXX KYY KZZ KXY KXZ KYZ");
            if(p.phases.size()==phase_limit)throw std::invalid_argument("Laminate supports at most 256 phases.");
            StaticLaminatePhase ph{};ph.thickness_weight=finite(t[1]);
            if(ph.thickness_weight<0.)throw std::invalid_argument("Laminate phase weight cannot be negative.");
            for(std::size_t i=0;i<6;++i)ph.tensor[i]=finite(t[i+2]);
            p.phases.push_back(ph);
            break;
        }
        if(stage<4)++stage;
    }
    if(stage!=4||p.phases.empty())throw std::invalid_argument("Laminate input requires its complete header and at least one phase.");
    if(std::none_of(p.phases.begin(),p.phases.end(),[](const auto& x){return x.thickness_weight>0.;}))
        throw std::invalid_argument("Laminate requires at least one positive phase weight.");
    return p;
}
void num(std::ostream& o,double d){
    if(!std::isfinite(d))throw std::runtime_error("Laminate result contains a nonfinite number.");
    o<<(d==0.?0.:d);
}
template<class A>void arr(std::ostream& o,const A& a){
    o<<'[';bool first=true;for(double v:a){if(!first)o<<',';first=false;num(o,v);}o<<']';
}
}
int run_laminate_sensitivity(const fs::path& input){
    const auto p=read(input);
    const auto model=homogenize_anisotropic_static_laminate(p.phases,p.normal,p.gradient);
    const auto d=differentiate_anisotropic_static_laminate_energy(p.phases,p.normal,p.gradient);
    if(d.phases.size()!=p.phases.size()||model.effective_energy!=d.effective_energy)
        throw std::runtime_error("Laminate sensitivity/model result mismatch.");
    // Assemble the entire deterministic response only after successful validation and solve.
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(std::numeric_limits<double>::max_digits10);
    o<<"{\"schema\":\"toxal.laminate_sensitivity.v1\",\"status\":\"ok\","
       "\"model\":\"flat_periodic_static_cell_fixed_mean_gradient\",\"units\":\"thermal_si\","
       "\"tensor_order\":[\"xx\",\"yy\",\"zz\",\"xy\",\"xz\",\"yz\"],"
       "\"normal_axis\":\""<<static_cast<char>('x'+p.normal)<<"\",\"mean_gradient_K_per_m\":";
    arr(o,p.gradient);o<<",\"effective_tensor_W_per_mK\":";arr(o,model.effective_tensor);
    o<<",\"effective_energy_W_K_per_m3\":";num(o,d.effective_energy);
    o<<",\"phases\":[";
    for(std::size_t j=0;j<p.phases.size();++j){
        if(j)o<<',';
        o<<"{\"index\":"<<j<<",\"thickness_weight\":";num(o,p.phases[j].thickness_weight);
        o<<",\"tensor_W_per_mK\":";arr(o,p.phases[j].tensor);
        o<<",\"tensor_derivatives_K2_per_m2\":";arr(o,d.phases[j].tensor_entries);
        o<<",\"fraction_insertion_derivative_W_K_per_m3\":";num(o,d.phases[j].fraction_insertion);
        o<<",\"relative_weight_derivative_W_K_per_m3\":";num(o,d.phases[j].relative_weight);o<<'}';
    }
    o<<"]}\n";
    if(!o)throw std::runtime_error("Could not format laminate JSON.");
    std::cout<<o.str();return 0;
}
}
