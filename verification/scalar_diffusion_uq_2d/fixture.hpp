#pragma once
#include "toxal/physics/scalar_diffusion_uq_2d.hpp"
namespace fixture {
inline toxal::physics::DiffusionUQRectangle2D problem(){
    return {1,1,[](double,double){return 1.;},[](double x,double y){return 2*(x*(1-x)+y*(1-y));},[](double,double){return 0.;}};
}
inline toxal::linalg::SolverOptions solver(){
    return {10000,1e-12,1e-15,toxal::linalg::PreconditionerType::Jacobi};
}
}
