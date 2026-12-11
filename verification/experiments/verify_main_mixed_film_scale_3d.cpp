#include "toxal/fem/transient_heat_3d.hpp"
#include "linux_process_peak.hpp"
#include "checkpoint_sink_probe.hpp"
#include "toxal/io/thermal_checkpoint_3d.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <sys/resource.h>

int main(int argc,char** argv) {
    using namespace toxal::fem;
    const auto require=[](bool ok,const char* what){if (!ok) throw std::runtime_error(what);};
    try {
        require(argc>=3 && argc<=5,
            "Usage: verify PROFILE OUTPUT [--fault | (--save|--resume|--rewrite|--inspect|--wrong-coordinates|--wrong-connectivity) CHECKPOINT]");
        const std::string_view size=argv[1], mode=argc>=4 ? argv[3] : "";
        require(size=="mixed-base" || size=="mixed-double" || size=="mixed-triple" || size=="mixed-mega","Unknown scale");
        const bool fault=mode=="--fault", save=mode=="--save", resume=mode=="--resume";
        const bool rewrite=mode=="--rewrite", inspect=mode=="--inspect";
        const bool wrong_coordinates=mode=="--wrong-coordinates", wrong_connectivity=mode=="--wrong-connectivity";
        require(argc==3 || (argc==4 && fault) ||
            (argc==5 && (save || resume || rewrite || inspect || wrong_coordinates || wrong_connectivity)),
            "Unknown mode or missing checkpoint path");
        std::ofstream trace;
        const auto bits=[&](std::uint64_t x) {
            for (unsigned i=0;i<64;i+=8) trace.put(static_cast<char>((x>>i)&255U));
        };
        const auto value=[&](double v){bits(std::bit_cast<std::uint64_t>(v));};
        constexpr double area=.125, ratio=1e4, start=.25, step=.125;
        const auto g=[](double t){return 1+.25*t;};
        const auto phi=[](double x){return x<=.5 ? x/ratio : .5/ratio+(x-.5);};
        const auto c=[](double x){return x<=.5 ? 4000. : 4.;};
        constexpr double ambient=300, h_static=10;
        const auto q=[](double t){return 40+20*t;};
        const auto t_right=[&](double t){return ambient-q(t)/h_static;};
        const auto temp=[&](double x,double t){return t_right(t)+q(t)*(phi(x)-phi(1))/g(t);};
        auto box=make_box_mesh_3d(0,1,0,.5,0,.25,size=="mixed-base" ? 64 : 128,
                                  size=="mixed-mega" ? 128 : size=="mixed-triple" ? 96 : 64,
                                  size=="mixed-mega" ? 48 : 32);
        TransientHeat3DProblem p;
        p.diffusion.mesh=std::move(box.mesh);
        const std::size_t expected_cells=size=="mixed-base" ? 786432U :
            size=="mixed-double" ? 1572864U : size=="mixed-triple" ? 2359296U : 4718592U;
        require(p.diffusion.mesh.elements.size()==expected_cells,"Unexpected cell count");
        // One evaluation per tetrahedral quadrature point. Fail on the last
        // point, so both assembly paths already hold all preceding cells.
        const std::size_t final_sample=4*expected_cells;
        std::size_t bad_endpoint_samples=0;
        p.time_dependent_diffusivity=[&](double x,double,double,double t) {
            if (fault && t==start+2*step && ++bad_endpoint_samples==final_sample) return -1.;
            return (x<=.5 ? ratio : 1.)*g(t);
        };
        p.time_dependent_volumetric_capacity=[&](double x,double,double,double t){return c(x)*g(t);};
        p.time_dependent_source=[&](double x,double,double,double t) {
            return c(x)*(.25*t_right(t)-2*g(t)+20*(phi(x)-phi(1)));
        };
        const auto& mesh=p.diffusion.mesh;
        if (wrong_coordinates) p.diffusion.mesh.nodes.front().z=1e-6;
        if (wrong_connectivity) {
            auto& elements=p.diffusion.mesh.elements;
            std::iter_swap(elements.end()-1,elements.end()-2);
        }
        if (resume || rewrite || inspect || wrong_coordinates || wrong_connectivity) {
            std::ifstream input(argv[4],std::ios::binary);
            require(static_cast<bool>(input),"Cannot open checkpoint");
            const auto read_start=std::chrono::steady_clock::now();
            auto loaded=toxal::io::read_transient_heat_checkpoint_3d(input,mesh);
            const double read_seconds=std::chrono::duration<double>(
                std::chrono::steady_clock::now()-read_start).count();
            input.close();
            require(!wrong_coordinates && !wrong_connectivity,"Expected wrong mesh rejection");
            require(loaded.time==start+step && loaded.temperature.size()==mesh.nodes.size(),
                    "Wrong saved endpoint");
            if (inspect) {
                std::cout<<"time,nodes,first_K,last_K,read_s\n"<<std::setprecision(17)
                    <<loaded.time<<','<<loaded.temperature.size()<<','
                    <<loaded.temperature.front()<<','<<loaded.temperature.back()<<','<<read_seconds<<'\n';
                return 0;
            }
            if (rewrite) {
                require(std::filesystem::path(argv[2])!=std::filesystem::path(argv[4]),
                        "Rewrite output must be a separate file");
                std::ofstream file(argv[2],std::ios::binary);
                require(static_cast<bool>(file),"Cannot open rewrite destination");
                thermal_witness::CheckpointSinkProbe sink(*file.rdbuf());
                std::ostream out(&sink);
                const auto begin=std::chrono::steady_clock::now();
                toxal::io::write_transient_heat_checkpoint_3d(out,mesh,loaded.time,loaded.temperature);
                file.close();
                require(static_cast<bool>(file),"Checkpoint rewrite did not finish");
                const double write_seconds=std::chrono::duration<double>(
                    std::chrono::steady_clock::now()-begin).count();
                rusage usage{};
                require(getrusage(RUSAGE_SELF,&usage)==0,"Cannot measure RSS");
                std::cout<<"cells,bytes,largest_write_request,first_write_RSS_KiB,peak_RSS_KiB,read_s,write_s\n"
                    <<std::setprecision(17)<<mesh.elements.size()<<','<<sink.bytes_written<<','
                    <<sink.largest_write_request<<','<<sink.first_write_rss_kib<<','<<usage.ru_maxrss<<','
                    <<read_seconds<<','<<write_seconds<<'\n';
                return 0;
            }
            p.initial_temperature=std::move(loaded.temperature);
        } else {
            for (const auto& v:mesh.nodes) p.initial_temperature.push_back(temp(v.x,start));
        }
        trace.open(argv[2],std::ios::binary);
        require(static_cast<bool>(trace),"Cannot open trace");
        std::size_t static_faces=0, dynamic_faces=0;
        for (const auto& face:box.boundary_faces) {
            const auto on=[&](double x) {
                return std::ranges::all_of(face,[&](auto k){return mesh.nodes[k].x==x;});
            };
            if (on(0)) p.time_dependent_dirichlet_faces.push_back({face,
                [&](double,double,double,double t){return temp(0,t);}});
            if (on(1)) {
                const bool lower=std::ranges::all_of(face,[&](auto k){return mesh.nodes[k].y<=.25;});
                if (lower) {
                    ++static_faces;
                    p.diffusion.robin_faces.push_back({face,
                        [](double,double,double){return h_static;},
                        [](double,double,double){return ambient;}});
                } else {
                    ++dynamic_faces;
                    p.time_dependent_robin_faces.push_back({face,
                        [](double,double,double,double t){return 10+4*t;},
                        [&](double,double,double,double t){return t_right(t)+q(t)/(10+4*t);}});
                }
            }
        }
        require(static_faces==dynamic_faces && static_faces>0,"Unexpected film partition");
        TransientHeat3DOptions o;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.start_time=resume ? start+step : start; o.time_step=step; o.steps=save || resume ? 1U : 2U;
        o.solver_options={4000,1e-12,1e-13,toxal::linalg::PreconditionerType::IncompleteCholesky0};
        o.retain_step_solutions=false;
        double field_error=0,storage_error=0,reaction_error=0,robin_error=0,source_error=0,balance=0;
        std::size_t frames=0,iterations=0;
        o.on_step=[&](std::size_t i,double t,const auto& field) {
            require(i==frames++ && t==o.start_time+i*step && field.size()==mesh.nodes.size(),"Invalid accepted timeline");
            bits(i+(resume ? 1U : 0U)); value(t); bits(field.size());
            for (std::size_t j=0;j<field.size();++j) {
                const auto err=std::abs(field[j]-temp(mesh.nodes[j].x,t));
                require(std::isfinite(err),"Nonfinite computed temperature");
                field_error=std::max(field_error,err);
                value(field[j]);
            }
        };
        const auto t0=std::chrono::steady_clock::now();
        bool rejected=false;
        const auto r=[&] {
            try {
                return solve_transient_heat_3d(p,o);
            } catch (const std::invalid_argument& e) {
                if (!fault) throw;
                require(bad_endpoint_samples==final_sample,"Fault was not reached at the last sample");
                require(frames==2,"Invalid endpoint published a frame, or earlier step failed");
                require(std::string_view(e.what()).find("conductivity")!=std::string_view::npos,
                        "Fault did not fail for invalid conductivity");
                rejected=true;
                std::cout<<"invalid_endpoint_rejected,frames,cells,endpoint_samples,message\n1,"<<frames<<','
                         <<mesh.elements.size()<<','<<bad_endpoint_samples<<','<<e.what()<<'\n';
                return TransientHeat3DResult{};
            }
        }();
        if (fault) {
            require(rejected,"Invalid endpoint returned without throwing");
            trace.close();
            require(static_cast<bool>(trace),"Failed to write accepted prefix");
            return 0;
        }
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        require(frames==o.steps+1 && r.diagnostics.size()==o.steps && r.linear_solvers.size()==o.steps,"Incomplete solve");
        for (std::size_t i=0;i<o.steps;++i) {
            const double a=o.start_time+i*step,b=a+step;
            const auto& d=r.diagnostics.at(i);
            const auto& cg=r.linear_solvers.at(i);
            require(d.neumann_energy==0,"Unexpected Neumann input");
            for (const double observed : {d.heat_content,d.source_energy,d.robin_energy,
                    d.dirichlet_energy,d.balance_residual,cg.initial_residual_norm,cg.residual_norm}) {
                require(std::isfinite(observed),"Nonfinite thermal or solver diagnostic");
            }
            const auto heat=[&](double t) {
                return area*.5*g(t)*(c(.25)*temp(.25,t)+c(.75)*temp(.75,t));
            };
            const double reaction=area*.5*step*(q(a)+q(b));
            storage_error=std::max(storage_error,std::abs(d.heat_content-heat(b)));
            reaction_error=std::max(reaction_error,std::abs(d.dirichlet_energy+reaction));
            robin_error=std::max(robin_error,std::abs(d.robin_energy-reaction));
            source_error=std::max(source_error,std::abs(d.source_energy-(heat(b)-heat(a))));
            balance=std::max(balance,std::abs(d.balance_residual));
            require(cg.converged && cg.residual_norm<=std::max(1e-13,1e-12*cg.initial_residual_norm),
                    "Unverified CG residual");
            iterations+=cg.iterations;
            value(d.heat_content); value(d.source_energy); value(d.robin_energy);
            value(d.neumann_energy); value(d.dirichlet_energy); value(d.balance_residual);
            bits(cg.iterations); value(cg.initial_residual_norm); value(cg.residual_norm);
        }
        trace.close();
        require(static_cast<bool>(trace),"Failed to write trace");
        struct rusage usage{};
        require(getrusage(RUSAGE_SELF,&usage)==0,"Cannot measure RSS");
        std::cout<<"cells,ratio,frames,iterations,max_field_K,max_storage_J,max_reaction_J,max_robin_J,max_source_J,max_balance_J,solver_s,peak_KiB,peak_virtual_KiB\n"
                 <<std::setprecision(17)<<mesh.elements.size()<<','<<ratio<<','<<frames<<','<<iterations<<','
                 <<field_error<<','<<storage_error<<','<<reaction_error<<','<<robin_error<<','<<source_error<<','<<balance<<','<<elapsed<<','
                 <<usage.ru_maxrss<<','<<thermal_witness::peak_virtual_kib()<<'\n';
        require(field_error<2e-7 && storage_error<1e-5 && reaction_error<1e-6 && robin_error<1e-8 &&
                source_error<1e-8 && balance<1e-6,
                "Manufactured physical gate exceeded");
        if (save) {
            const std::filesystem::path destination=argv[4];
            auto staging=destination;
            staging += ".partial";
            try {
                std::ofstream output(staging,std::ios::binary);
                require(static_cast<bool>(output),"Cannot open checkpoint staging file");
                toxal::io::write_transient_heat_checkpoint_3d(output,mesh,r.final_time,r.temperature);
                output.close();
                require(static_cast<bool>(output),"Cannot close checkpoint staging file");
                std::filesystem::rename(staging,destination);
            } catch (...) {
                std::error_code ignored;
                std::filesystem::remove(staging,ignored);
                throw;
            }
        }
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 1;
    }
}
