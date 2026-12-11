#include "toxal/fem/transient_heat_3d.hpp"
#include "linux_process_peak.hpp"
#include "../../src/fem/transient_heat_3d_internal.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <sys/resource.h>

int main(int argc, char** argv) {
    using namespace toxal::fem;
    using Clock = std::chrono::steady_clock;
    const auto require = [](bool ok, const char* what) { if (!ok) throw std::runtime_error(what); };
    try {
        require(argc == 5, "Usage: verify {small,base,double,triple,mega} {static,static-k,static-c} {prepare,solve,fault} TRACE");
        const std::string_view size = argv[1], mode = argv[2], phase = argv[3];
        require(size=="small" || size=="base" || size=="double" || size=="triple" || size=="mega", "Invalid size");
        require(mode=="static" || mode=="static-k" || mode=="static-c", "Invalid materials");
        require(phase=="prepare" || phase=="solve" || phase=="fault", "Invalid phase");
        const bool dynamic_c = mode=="static-k", dynamic_k = mode=="static-c";
        std::ofstream trace(argv[4], std::ios::binary);
        require(static_cast<bool>(trace), "Cannot open trace");
        const auto bits = [&](std::uint64_t u) {
            for (unsigned i=0; i<64; i+=8) trace.put(static_cast<char>((u>>i)&255U));
        };
        const auto value = [&](double v) {
            require(std::isfinite(v), "Nonfinite result");
            bits(std::bit_cast<std::uint64_t>(v));
        };
        const auto rss = [&] {
            struct rusage usage{};
            require(getrusage(RUSAGE_SELF,&usage)==0, "Cannot measure RSS");
            return usage.ru_maxrss;
        };

        constexpr double area=.125, ratio=1e4, start=.25, step=.125;
        constexpr double base_ambient=300, base_h=10;
        const auto phi = [](double x) { return x<=.5 ? x/ratio : .5/ratio+(x-.5); };
        const auto k0 = [](double x) { return x<=.5 ? ratio : 1.; };
        const auto c0 = [](double x) { return x<=.5 ? 4000. : 4.; };
        const auto slope = [&](double t) { return dynamic_k ? 50. : 40.+20.*t; };
        const auto q = [&](double t) { return slope(t)*(dynamic_k ? 1.+.25*t : 1.); };
        const auto right = [&](double t) { return base_ambient-q(t)/base_h; };
        const auto T = [&](double x, double t) { return right(t)+slope(t)*(phi(x)-phi(1.)); };
        const auto g = [&](double t) { return dynamic_c ? 1.+.25*t : 1.; };
        const auto energy = [&](double t) {
            return area*.5*g(t)*(c0(.25)*T(.25,t)+c0(.75)*T(.75,t));
        };

        const std::size_t nx = size=="small" ? 16 : size=="base" ? 64 : 128;
        const std::size_t ny = size=="small" ? 16 : size=="mega" ? 128 : size=="triple" ? 96 : 64;
        const std::size_t nz = size=="small" ? 16 : size=="mega" ? 48 : 32;
        auto box = make_box_mesh_3d(0,1,0,.5,0,.25,nx,ny,nz);
        TransientHeat3DProblem p;
        p.diffusion.mesh = std::move(box.mesh);
        const auto& mesh = p.diffusion.mesh;
        require(mesh.elements.size()==6*nx*ny*nz, "Invalid cell count");
        if (dynamic_k) {
            p.time_dependent_diffusivity = [&](double x,double,double,double t) {
                return k0(x)*(1.+.25*t);
            };
        } else {
            p.diffusion.diffusivity = [&](double x,double,double) { return k0(x); };
        }
        if (dynamic_c) {
            p.time_dependent_volumetric_capacity = [&](double x,double,double,double t) {
                return c0(x)*g(t);
            };
        } else {
            p.volumetric_capacity = [&](double x,double,double) { return c0(x); };
        }
        p.time_dependent_source = [&](double x,double,double,double t) {
            const double dt = (dynamic_k ? -1.25 : -2.+20.*(phi(x)-phi(1.)));
            return c0(x)*((dynamic_c ? .25*T(x,t) : 0.)+g(t)*dt);
        };
        std::size_t static_samples=0, frames=0;
        if (phase=="fault") {
            p.diffusion.source = [&](double,double,double) {
                return ++static_samples==4*mesh.elements.size()
                    ? std::numeric_limits<double>::quiet_NaN() : 0.;
            };
        }
        for (const auto& v : mesh.nodes) p.initial_temperature.push_back(T(v.x,start));
        std::size_t static_faces=0, varying_faces=0;
        for (const auto& face : box.boundary_faces) {
            const auto on = [&](double x) {
                return std::ranges::all_of(face,[&](auto i) { return mesh.nodes[i].x==x; });
            };
            if (on(0)) {
                p.time_dependent_dirichlet_faces.push_back({face,
                    [&](double,double,double,double t) { return T(0,t); }});
            }
            if (on(1)) {
                const bool lower=std::ranges::all_of(face,[&](auto i) { return mesh.nodes[i].y<=.25; });
                if (lower) {
                    ++static_faces;
                    p.diffusion.robin_faces.push_back({face,
                        [](double,double,double) { return base_h; },
                        [](double,double,double) { return base_ambient; }});
                } else {
                    ++varying_faces;
                    p.time_dependent_robin_faces.push_back({face,
                        [](double,double,double,double t) { return 10.+4.*t; },
                        [&](double,double,double,double t) { return right(t)+q(t)/(10.+4.*t); }});
                }
            }
        }
        require(static_faces==varying_faces && static_faces>0, "Unexpected film partition");
        const auto done = [&] {
            trace.close();
            require(static_cast<bool>(trace), "Failed to write trace");
        };

        if (phase=="prepare") {
            const auto t0 = Clock::now();
            const auto op = detail::prepare_transient_heat_3d(p,start);
            const double elapsed = std::chrono::duration<double>(Clock::now()-t0).count();
            const auto peak = rss();
            require((op.mass.non_zeros()==0)==dynamic_c, "Unexpected prepared mass");
            require(op.robin.non_zeros()>0 &&
                (op.stiffness.exactly_equal(op.robin)==dynamic_k), "Unexpected film/stiffness");
            for (const auto* matrix : {&op.mass,&op.stiffness,&op.robin}) {
                bits(matrix->rows()); bits(matrix->columns()); bits(matrix->non_zeros());
                matrix->for_each_nonzero([&](auto row, auto col, auto v) {
                    bits(row); bits(col); value(v);
                });
            }
            for (const auto* vector : {&op.volume_load,&op.neumann_load,&op.ambient_load,
                     &op.total_load,&op.capacity_weights,&op.element_jacobians,&op.initial_state}) {
                bits(vector->size());
                for (double v : *vector) value(v);
            }
            done();
            std::cout << "cells,mode,mass_nnz,stiffness_nnz,robin_nnz,seconds,peak_KiB\n"
                << std::setprecision(17) << mesh.elements.size()<<','<<mode<<','
                << op.mass.non_zeros()<<','<<op.stiffness.non_zeros()<<','<<op.robin.non_zeros()<<','
                << elapsed<<','<<peak<<'\n';
            return 0;
        }

        TransientHeat3DOptions o;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.start_time=start; o.time_step=step; o.steps=2;
        o.solver_options={4000,1e-12,1e-13,toxal::linalg::PreconditionerType::IncompleteCholesky0};
        o.retain_step_solutions=false;
        double field_error=0, storage_error=0, reaction_error=0, robin_error=0, source_error=0, balance=0;
        std::size_t iterations=0;
        o.on_step=[&](std::size_t i, double t, const auto& u) {
            require(i==frames++ && t==start+i*step && u.size()==mesh.nodes.size(), "Invalid published field");
            bits(i); value(t); bits(u.size());
            for (std::size_t j=0;j<u.size();++j) {
                value(u[j]);
                field_error=std::max(field_error,std::abs(u[j]-T(mesh.nodes[j].x,t)));
            }
        };
        const auto t0 = Clock::now();
        TransientHeat3DResult r;
        try {
            r=solve_transient_heat_3d(p,o);
        } catch (const std::invalid_argument& e) {
            if (phase!="fault") throw;
            require(frames==0 && static_samples==4*mesh.elements.size(), "Wrong static failure stage");
            require(std::string_view(e.what())=="Transient 3D source must be finite.", "Wrong error");
            done();
            std::cout<<"cells,mode,frames,source_samples,error\n"<<mesh.elements.size()<<','
                <<mode<<','<<frames<<','<<static_samples<<','<<e.what()<<'\n';
            return 0;
        }
        const double elapsed=std::chrono::duration<double>(Clock::now()-t0).count();
        require(phase!="fault", "Invalid static source was accepted");
        require(frames==3 && r.diagnostics.size()==2 && r.linear_solvers.size()==2, "Incomplete solve");
        for (std::size_t i=0;i<o.steps;++i) {
            const double a=start+i*step,b=a+step;
            const auto& d=r.diagnostics.at(i);
            const auto& cg=r.linear_solvers.at(i);
            const double reaction=area*.5*step*(q(a)+q(b));
            for (double v : {d.heat_content,d.source_energy,d.robin_energy,d.neumann_energy,
                    d.dirichlet_energy,d.balance_residual,cg.initial_residual_norm,cg.residual_norm}) value(v);
            bits(cg.iterations);
            require(d.neumann_energy==0. && cg.converged &&
                    cg.residual_norm<=std::max(1e-13,1e-12*cg.initial_residual_norm), "Invalid diagnostics");
            storage_error=std::max(storage_error,std::abs(d.heat_content-energy(b)));
            reaction_error=std::max(reaction_error,std::abs(d.dirichlet_energy+reaction));
            robin_error=std::max(robin_error,std::abs(d.robin_energy-reaction));
            source_error=std::max(source_error,std::abs(d.source_energy-(energy(b)-energy(a))));
            balance=std::max(balance,std::abs(d.balance_residual));
            iterations+=cg.iterations;
        }
        done();
        std::cout<<"cells,mode,frames,iterations,max_field_K,max_storage_J,max_reaction_J,"
            "max_robin_J,max_source_J,max_balance_J,seconds,peak_KiB,peak_virtual_KiB\n"
            <<std::setprecision(17)<<mesh.elements.size()<<','<<mode<<','<<frames<<','<<iterations<<','
            <<field_error<<','<<storage_error<<','<<reaction_error<<','<<robin_error<<','
            <<source_error<<','<<balance<<','<<elapsed<<','<<rss()<<','
            <<thermal_witness::peak_virtual_kib()<<'\n';
        require(field_error<2e-7 && storage_error<1e-5 && reaction_error<1e-6 && robin_error<1e-8 &&
                source_error<1e-8 && balance<1e-6, "Manufactured physical gate exceeded");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
