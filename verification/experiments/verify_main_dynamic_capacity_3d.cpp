#include "toxal/fem/transient_heat_3d.hpp"
#include "toxal/io/thermal_checkpoint_3d.hpp"
#include "linux_process_peak.hpp"

#include <chrono>
#include <cstdlib>
#include <optional>

#include <algorithm>
#include <filesystem>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <stdexcept>
#include <string_view>
#include <vector>
#include <sys/resource.h>

int main(int argc, char** argv) {
    using namespace toxal::fem;
    const auto require = [](bool ok, const char* msg) {
        if (!ok) throw std::runtime_error(msg);
    };
    try {
        require(argc==5 || argc==6 || argc==8 || argc==9 || argc==10,
                "Usage: verify RATIO absolute|moving|wrong wide|huge|ultra|max|extreme|stretch|frontier|scale30 TRACE"
                " [STEPS [--ledger LEDGER | --resume CHECKPOINT LEDGER | --resume-v2 CHECKPOINT LEDGER | --fault CHECKPOINT LEDGER |"
                " --save CHECKPOINT LEDGER SAVE_STEP | --save-v2 CHECKPOINT LEDGER SAVE_STEP | --stream-save-v2 FIFO LEDGER SAVE_STEP]]");
        const auto steps=argc>=6 ? std::stoull(argv[5]) : 2U;
        require(steps>0 && steps<=128,"Steps out of witness range");
        const std::string_view action=argc>=8 ? argv[6] : "";
        const bool ledger_only=argc==8 && action=="--ledger";
        const bool stream_save=action=="--stream-save-v2";
        const bool require_crc=action=="--resume-v2", save_crc=action=="--save-v2" || stream_save;
#ifndef TOXAL_WITNESS_CHECKPOINT_V2
        require(!require_crc && !save_crc,"Verified replay witness requires TOXAL_WITNESS_CHECKPOINT_V2");
#endif
        const bool saving=action=="--save" || save_crc, resuming=action=="--resume" || require_crc,
                   fault=action=="--fault";
        const auto save_step=saving && argc==10 ? std::stoull(argv[9]) : 0U;
        require((argc<8) || ledger_only || (argc==9 && (resuming || (fault && steps==1))) ||
                (argc==10 && saving && save_step>0 && save_step<steps), "Invalid restart operation");
        const double ratio = std::stod(argv[1]);
        const std::string_view mode = argv[2];
        const std::string_view scale=argv[3];
        std::ofstream trace(argv[4], std::ios::binary | std::ios::trunc);
        require(static_cast<bool>(trace), "Unable to open field trace");
        require(scale=="wide" || scale=="huge" || scale=="ultra" || scale=="max" || scale=="extreme" || scale=="stretch" || scale=="frontier" || scale=="scale30","Unknown mesh scale");
        require(std::isfinite(ratio) && ratio >= 1.0 && ratio <= 1e10,
                "Ratio outside experiment domain");
        require(mode == "absolute" || mode == "moving" || mode == "wrong",
                "Unknown reference mode");
        const bool huge=scale!="wide";
        const std::size_t nx=huge ? 128u : 64u;
        const std::size_t ny=huge ? 128u : 64u;
        const std::size_t nz=scale=="scale30" ? 306u : scale=="frontier" ? 208u : scale=="stretch" ? 192u : scale=="extreme" ? 160u : scale=="max" ? 128u : scale=="ultra" ? 96u : huge ? 64u : 32u;
        constexpr double area=.125, start=.25, dt=.125;
        double solve_start=start;
        constexpr double budget=1e-6;
        const double base = mode == "absolute" ? 300.0 : 0.0;
        const double drift = mode == "absolute" ? 2.0 : 0.0;
        const auto phi = [ratio](double x) {
            return x <= .5 ? x/ratio : .5/ratio + (x-.5);
        };
        const auto exact = [&](double x, double t) {
            return (base+drift*t)+(40+20*t)*phi(x);
        };
        const auto c = [](double x) {return x <= .5 ? 4000.0 : 4.0;};
        auto box=make_box_mesh_3d(0,1,0,.5,0,.25,nx,ny,nz);
        TransientHeat3DProblem p;
        p.diffusion.mesh=std::move(box.mesh);
        const auto& mesh=p.diffusion.mesh;
        for (const auto& cell : mesh.elements) {
            const double x=(mesh.nodes[cell[0]].x+mesh.nodes[cell[1]].x+
                            mesh.nodes[cell[2]].x+mesh.nodes[cell[3]].x)/4;
            p.diffusion.cell_diffusivity.push_back(c(x)>4 ? ratio : 1.0);
        }
        const bool constant_materials = std::getenv("TOXAL_STATIC_MATERIALS") != nullptr;
        require(!constant_materials || (mode=="moving" && !fault && !saving && !resuming),
                "The static-material control requires the normal moving run");
        const double capacity_slope=constant_materials ? 0.0 : .25;
        const auto factor=[capacity_slope](double t){return 1+capacity_slope*t;};
        const auto source_factor=[&](double x,double t) {
            return capacity_slope*exact(x,t)+factor(t)*(drift+20*phi(x));
        };
        std::size_t fault_samples=0;
        const auto last_capacity_sample=4*mesh.elements.size();
        std::ofstream sample_memory;
        if (const char* path=std::getenv("TOXAL_CAPACITY_MEMORY_CSV")) {
            sample_memory.open(path, std::ios::trunc);
            require(static_cast<bool>(sample_memory), "Unable to open capacity-memory samples");
            sample_memory<<"time,rss_kib,virtual_kib\n"<<std::setprecision(17);
        }
        std::optional<double> sampled_time;
        if (constant_materials) {
            p.volumetric_capacity=[&](double x,double y,double){return c(x)*(1+y);};
        } else p.time_dependent_volumetric_capacity=[&](double x,double y,double,double t) {
            if (sample_memory.is_open() && (!sampled_time || *sampled_time!=t)) {
                const auto observation=thermal_witness::current_process_memory();
                sample_memory<<t<<','<<observation.rss_kib<<','<<observation.virtual_kib<<'\n';
                require(static_cast<bool>(sample_memory), "Unable to write capacity-memory sample");
                sampled_time=t;
            }
            if (fault && t==solve_start+dt && ++fault_samples==last_capacity_sample) return -1.0;
            return c(x)*(1+y)*factor(t);
        };
        p.time_dependent_source=[&](double x,double y,double,double t) {
            // Wrong-offset control removes C r' but omits C' r.
            return c(x)*(1+y)*(source_factor(x,t)+
                (mode=="wrong" ? capacity_slope*(300+2*t) : 0.0));
        };
        for (const auto& n : mesh.nodes) p.initial_temperature.push_back(exact(n.x,start));
        for (const auto& face : box.boundary_faces) {
            const auto on=[&](double x) {
                return std::ranges::all_of(face,[&](auto i){return mesh.nodes[i].x == x;});
            };
            if (on(0)) p.time_dependent_dirichlet_faces.push_back({face,
                [&](double,double,double,double t){return base+drift*t;}});
            if (on(1)) p.time_dependent_robin_faces.push_back({face,
                [](double,double,double,double t){return 10+4*t;},
                [&](double,double,double,double t){return exact(1,t)+(40+20*t)/(10+4*t);}});
        }

        if (resuming || fault) {
            std::ifstream checkpoint(argv[7], std::ios::binary);
            require(static_cast<bool>(checkpoint), "Unable to open input checkpoint");
            auto loaded =
#ifdef TOXAL_WITNESS_CHECKPOINT_V2
                require_crc ? toxal::io::read_verified_transient_heat_checkpoint_3d(checkpoint,mesh) :
#endif
                toxal::io::read_transient_heat_checkpoint_3d(checkpoint,mesh);
            require(loaded.time>=start && std::fmod(loaded.time-start,dt)==0.0,
                    "Checkpoint off witness time grid");
            solve_start=loaded.time;
            p.initial_temperature=std::move(loaded.temperature);
        }
        std::ofstream ledger;
        if (!action.empty()) {
            ledger.open(argv[ledger_only ? 7 : 8],std::ios::trunc);
            require(static_cast<bool>(ledger),"Unable to open diagnostic ledger");
            ledger<<std::setprecision(17);
        }

        // Independent wall conduction from the actual P1 face-adjacent
        // fields. Each wall triangle has one off-wall tetra vertex. Because
        // all three wall vertex temperatures are equal, grad_x is exactly
        // (u_off-u_wall)/dx, with no assembled matrix or PDE residual.
        struct Sample { std::size_t wall, off; };
        std::vector<Sample> wall;
        for (const auto& cell : mesh.elements) {
            unsigned n_on=0;
            std::size_t on=0, off=0;
            for (auto id : cell) {
                if (mesh.nodes[id].x == 0.) { ++n_on; on=id; }
                else off=id;
            }
            if (n_on == 3) {
                require(mesh.nodes[off].x == 1.0/nx,"Unexpected wall tetra width");
                wall.push_back({on,off});
            }
        }
        require(wall.size() == 2*ny*nz,"Incomplete left wall coverage");

        std::vector<long double> wall_flux(steps+1), rounded_exact_wall_flux(steps+1);
        std::size_t published=0;
        double field_err=0, storage_err=0, reaction_err=0, balance=0;
        double geometric_err=0, quantized_err=0, weak_minus_geometric=0;
        double source_err=0, robin_err=0, residual_fraction=0;
        std::size_t iters=0;
        bool solved_ok=false, balance_reject=false;
        std::size_t rejected_step=0;
        double rejected_time=0, rejected_residual=0;
        std::string diagnostic;
        TransientHeat3DOptions o;
#ifdef TOXAL_WITNESS_EARLY_RELEASE_IC0
        o.release_obsolete_ic0_early = std::getenv("TOXAL_EARLY_RELEASE_IC0") != nullptr;
#endif
        o.start_time=solve_start; o.time_step=dt; o.steps=steps;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.retain_step_solutions=false;
        o.solver_options={4000,1e-12,1e-13,
                          toxal::linalg::PreconditionerType::IncompleteCholesky0};
        if (const char* cap=std::getenv("TOXAL_CG_ITERATION_CAP")) {
            std::size_t used=0;
            const auto count=std::stoull(cap,&used);
            require(used==std::string_view(cap).size() && count>=1 && count<=4000,
                    "Invalid witness CG iteration cap");
            o.solver_options.max_iterations=static_cast<std::size_t>(count);
        }
        using Clock=std::chrono::steady_clock;
        std::ofstream progress;
        if (const char* path=std::getenv("TOXAL_ENDURANCE_PROGRESS")) {
            progress.open(path,std::ios::trunc);
            require(static_cast<bool>(progress),"Unable to open endurance progress");
            progress<<std::setprecision(17)<<"type,index,physical_time,solver_seconds,field_max_error,wall_energy_error\n";
            progress.flush();
        }
        std::ofstream accepted_memory;
        if (const char* path=std::getenv("TOXAL_ENDURANCE_MEMORY")) {
            require(static_cast<bool>(progress),"Accepted memory requires the progress ledger");
            accepted_memory.open(path,std::ios::trunc);
            require(static_cast<bool>(accepted_memory),"Unable to open accepted memory ledger");
            accepted_memory<<"frame,rss_kib,virtual_kib,peak_rss_kib,peak_virtual_kib\n";
        }
        Clock::time_point solver_begin;
        Clock::duration callback_time{};
#ifdef TOXAL_WITNESS_PHASE_TIMINGS
        std::ofstream phases, cg_phases;
        if (const char* path=std::getenv("TOXAL_ENDURANCE_CG_TIMINGS")) {
            require(std::getenv("TOXAL_ENDURANCE_PHASES")!=nullptr,
                    "CG timings require the parent phase ledger");
            cg_phases.open(path,std::ios::trunc);
            require(static_cast<bool>(cg_phases),"Unable to open CG phase ledger");
            cg_phases<<std::setprecision(17)
                     <<"step,setup_s,matvec_s,preconditioner_s,matvec_calls,preconditioner_calls,factor_builds\n";
        }
        if (const char* path=std::getenv("TOXAL_ENDURANCE_PHASES")) {
            phases.open(path,std::ios::trunc);
            require(static_cast<bool>(phases),"Unable to open transient phase ledger");
            phases<<std::setprecision(17)
                  <<"step,loads_s,material_s,operators_s,rhs_s,linear_s,diagnostics_s\n";
            o.on_step_timings=[&](std::size_t step,const TransientHeatStepTimings3D& d) {
                const auto begin=Clock::now();
                phases<<step<<','<<d.endpoint_loads_seconds<<','<<d.material_seconds<<','
                      <<d.operator_seconds<<','<<d.rhs_seconds<<','<<d.linear_solve_seconds<<','
                      <<d.diagnostics_seconds<<'\n';
                phases.flush();
                require(static_cast<bool>(phases),"Unable to flush transient phase ledger");
                if (cg_phases.is_open()) {
                    const auto& cg=d.cg;
                    cg_phases<<step<<','<<cg.setup_seconds<<','<<cg.matvec_seconds<<','
                             <<cg.preconditioner_seconds<<','<<cg.matvec_calls<<','
                             <<cg.preconditioner_calls<<','<<cg.factor_builds<<'\n';
                    cg_phases.flush();
                    require(static_cast<bool>(cg_phases),"Unable to flush CG phase ledger");
                }
                callback_time+=Clock::now()-begin;
            };
        }
#endif
        const auto audit_step = [&](std::size_t step,
                const TransientHeatStepDiagnostics3D& d, const toxal::linalg::SolverResult& solver) {
            const auto k=step-1;
            const auto t=solve_start+step*dt;
            require(d.time==t,"Diagnostic time does not match accepted step");
            const double heat=factor(t)*area*1.25*.5*(c(.25)*exact(.25,t)+c(.75)*exact(.75,t));
            const double analytical=-area*dt*(40+20*(t-.5*dt));
            const double source=area*1.25*.5*dt*
                (c(.25)*source_factor(.25,t-.5*dt)+c(.75)*source_factor(.75,t-.5*dt));
            source_err=std::max(source_err,std::abs(d.source_energy-source));
            robin_err=std::max(robin_err,std::abs(d.robin_energy+analytical));
            require(d.neumann_energy==0.0, "Unexpected Neumann exchange");
            const auto geometric=(wall_flux[k]+wall_flux[k+1])*(dt*.5);
            const auto quantized=(rounded_exact_wall_flux[k]+rounded_exact_wall_flux[k+1])*(dt*.5);
            storage_err=std::max(storage_err,std::abs(d.heat_content-heat));
            reaction_err=std::max(reaction_err,std::abs(d.dirichlet_energy-analytical));
            balance=std::max(balance,std::abs(d.balance_residual));
            geometric_err=std::max(geometric_err,static_cast<double>(std::abs(geometric-analytical)));
            quantized_err=std::max(quantized_err,static_cast<double>(std::abs(quantized-analytical)));
            weak_minus_geometric=std::max(weak_minus_geometric,
                static_cast<double>(std::abs(d.dirichlet_energy-geometric)));
            const double gate=std::max(o.solver_options.absolute_tolerance,
                o.solver_options.relative_tolerance*solver.initial_residual_norm);
            residual_fraction=std::max(residual_fraction,solver.residual_norm/gate);
            require(solver.converged && std::isfinite(solver.residual_norm) &&
                    solver.residual_norm<=gate,"Returned result misses CG gate");
            iters+=solver.iterations;
        };
        const auto append_ledger = [&](std::size_t step, const TransientHeatStepDiagnostics3D& d,
                                       const toxal::linalg::SolverResult& solver) {
            if (ledger.is_open()) {
                ledger<<d.time<<','<<d.heat_content<<','<<d.source_energy<<','<<d.neumann_energy<<','
                      <<d.robin_energy<<','<<d.dirichlet_energy<<','<<d.balance_residual<<','
                      <<solver.iterations<<','<<solver.residual_norm<<','<<solver.initial_residual_norm
                      <<','<<(wall_flux[step-1]+wall_flux[step])*(dt*.5)<<'\n';
            }
        };
        const auto publish=[&](std::size_t step,double t,const auto& u,
                const TransientHeatStepDiagnostics3D* d, const toxal::linalg::SolverResult* solver) {
            const auto callback_begin=Clock::now();
            require(step == published && step < wall_flux.size() && t==solve_start+step*dt,
                    "Unexpected callback index or time");
            require(u.size() == mesh.nodes.size(),"Incomplete field");
            for (std::size_t i=0;i<u.size();++i) {
                const double e=std::abs(u[i]-exact(mesh.nodes[i].x,t));
                require(std::isfinite(e),"Non-finite field");
                field_err=std::max(field_err,e);
            }
            for (const auto& [on,off] : wall) {
                require(u[on]==exact(0,t),"Unexpected wall temperature");
                wall_flux[step] += static_cast<long double>(u[off])-u[on];
                rounded_exact_wall_flux[step] +=
                    static_cast<long double>(exact(mesh.nodes[off].x,t))-exact(0,t);
            }
            const long double factor=-static_cast<long double>(ratio)*nx*area/wall.size();
            wall_flux[step]*=factor;
            rounded_exact_wall_flux[step]*=factor;
            if (d && solver) {
                audit_step(step,*d,*solver);
                require(field_err<=2e-7 && storage_err<=1e-5 && reaction_err<=budget &&
                    balance<=budget && geometric_err<=budget && source_err<=budget && robin_err<=budget,
                    "Independent field/energy checks failed before publishing step");
                append_ledger(step,*d,*solver);
                if (ledger.is_open()) {
                    ledger.flush();
                    require(static_cast<bool>(ledger),"Unable to flush accepted step ledger");
                }
            }
            trace.write(reinterpret_cast<const char*>(u.data()),
                        static_cast<std::streamsize>(u.size()*sizeof(double)));
            require(static_cast<bool>(trace), "Unable to append field trace");
            ++published;
            if (progress.is_open()) {
                trace.flush();
                require(static_cast<bool>(trace), "Unable to flush trace before reporting progress");
                if (accepted_memory.is_open()) {
                    const auto current=thermal_witness::current_process_memory();
                    rusage usage{};
                    require(getrusage(RUSAGE_SELF,&usage)==0,"Unable to sample peak physical memory");
                    accepted_memory<<step<<','<<current.rss_kib<<','<<current.virtual_kib<<','
                                   <<usage.ru_maxrss<<','<<thermal_witness::peak_virtual_kib()<<'\n';
                    accepted_memory.flush();
                    require(static_cast<bool>(accepted_memory),"Unable to flush accepted memory ledger");
                }
                // Count only complete fields. Build the endurance witness
                // with streamed ledger support to commit both artifacts before
                // this marker; older compatible builds still audit on return.
                const auto energy=step ? (wall_flux[step-1]+wall_flux[step])*(dt*.5) : 0.L;
                const auto expected=step ? -area*dt*(40+20*(t-.5*dt)) : 0.;
                const auto seconds=std::chrono::duration<double>(callback_begin-solver_begin-callback_time).count();
                progress<<"field,"<<step<<','<<t<<','<<seconds<<','<<field_err<<','
                        <<std::abs(energy-expected)<<'\n';
                progress.flush();
                require(static_cast<bool>(progress),"Unable to write endurance progress");
            }
            if (saving && step==save_step) {
                const std::filesystem::path path(argv[7]);
                auto staging=path;
                if (stream_save) {
                    require(std::filesystem::is_fifo(std::filesystem::symlink_status(path)),
                            "Checkpoint streaming destination must be a FIFO.");
                } else {
                    staging+=".tmp";
                }
                std::ofstream file(staging,std::ios::binary | std::ios::trunc);
                require(static_cast<bool>(file),"Unable to open staging checkpoint");
#ifdef TOXAL_WITNESS_CHECKPOINT_V2
                if (save_crc) toxal::io::write_checksummed_transient_heat_checkpoint_3d(file,mesh,t,u);
                else
#endif
                toxal::io::write_transient_heat_checkpoint_3d(file,mesh,t,u);
                file.close();
                require(static_cast<bool>(file),"Unable to close staging checkpoint");
                if (!stream_save) std::filesystem::rename(staging,path);
            }
            callback_time+=Clock::now()-callback_begin;
        };
        o.on_step=[&](std::size_t step,double t,const auto& u) {
#ifdef TOXAL_WITNESS_STREAM_STEP_LEDGER
            if (step != 0) return;
#endif
            publish(step,t,u,nullptr,nullptr);
        };
#ifdef TOXAL_WITNESS_STREAM_STEP_LEDGER
        o.on_accepted_step=[&](std::size_t step,const auto& u,const auto& d,const auto& solver) {
            publish(step,d.time,u,&d,&solver);
        };
#endif
        const auto t0=Clock::now();
        solver_begin=t0;
        try {
            const auto result=solve_transient_heat_3d_with_balance_limit(p,budget,o);
            const auto solver_seconds=std::chrono::duration<double>(Clock::now()-solver_begin-callback_time).count();
            require(!fault && published == steps+1 && result.diagnostics.size() == steps &&
                    result.linear_solvers.size() == steps, "Incomplete or unexpectedly successful solution");
#ifndef TOXAL_WITNESS_STREAM_STEP_LEDGER
            for (std::size_t k=0;k<o.steps;++k) {
                audit_step(k+1,result.diagnostics.at(k),result.linear_solvers.at(k));
                append_ledger(k+1,result.diagnostics.at(k),result.linear_solvers.at(k));
            }
#endif
            if (progress.is_open()) {
                progress<<"return,"<<steps<<','<<(solve_start+steps*dt)<<','<<solver_seconds
                        <<','<<field_err<<','<<geometric_err<<'\n';
                progress.flush();
                require(static_cast<bool>(progress),"Unable to record completed solver runtime");
            }
            solved_ok=true;
        } catch (const TransientHeat3DBalanceLimitExceeded& e) {
            require(e.limit_joules()==budget && published==e.step(),
                    "Balance rejection published the invalid frame");
            rejected_step=e.step();
            rejected_time=e.time();
            rejected_residual=e.residual_joules();
            balance_reject=true;
        } catch (const std::invalid_argument& e) {
            require(fault && fault_samples==last_capacity_sample && published==1 &&
                    std::string_view(e.what()).find("capacity")!=std::string_view::npos,
                    e.what());
            trace.close();
            ledger.close();
            require(static_cast<bool>(trace) && static_cast<bool>(ledger),"Failed to close fault artifacts");
            std::cout<<"capacity_reject,"<<mesh.elements.size()<<','<<fault_samples<<','<<published<<'\n';
            std::cerr<<e.what()<<'\n';
            return 0;
        } catch (const std::runtime_error& e) {
            diagnostic=e.what();
            require(diagnostic.starts_with("Transient 3D step ") &&
                    diagnostic.find(" failed: ") != std::string::npos,e.what());
        }
        const char* classification = balance_reject ? "balance_reject" :
            !solved_ok ? "linear_reject" :
            field_err<=2e-7 && storage_err<=1e-5 && reaction_err<=budget &&
            balance<=budget && geometric_err<=budget && source_err<=budget && robin_err<=budget ? "pass" : "physical_reject";
        std::cout<<std::setprecision(17)<<mesh.elements.size()<<','<<ratio<<','<<mode<<','<<classification<<','<<published<<',';
        if (solved_ok) {
            std::cout<<iters<<','<<residual_fraction<<','<<field_err<<','<<storage_err<<','
                     <<reaction_err<<','<<geometric_err<<','<<quantized_err<<','<<weak_minus_geometric<<','<<balance<<','<<source_err<<','<<robin_err;
        } else {
            std::cout<<",,,,,,,,,,";
            std::cerr<<diagnostic<<'\n';
        }
        std::cout<<',';
        if (balance_reject) {
            std::cout<<rejected_step<<','<<rejected_time<<','<<rejected_residual;
        } else {
            std::cout<<",,";
        }
        const double seconds=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-t0).count();
        trace.close();
        require(static_cast<bool>(trace), "Unable to close field trace");
        if (ledger.is_open()) {
            ledger.close();
            require(static_cast<bool>(ledger),"Unable to close ledger");
        }
        rusage usage{};
        require(getrusage(RUSAGE_SELF,&usage)==0, "Unable to read process peak RSS");
        std::cout<<','<<seconds<<','<<usage.ru_maxrss<<','
                 <<thermal_witness::peak_virtual_kib()<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 1;
    }
}
