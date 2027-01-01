#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include "toxal/fem/tetrahedron_h1.hpp"
#include "enthalpy_quadrature_3d.hpp"
#include "nonlinear_heat_step_3d_internal.hpp"
#include "transient_heat_3d_internal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>

namespace toxal::fem {
namespace {

double valid_secant(const NonlinearHeatMaterial3D& m,double a,double b) {
    const auto secant=m.enthalpy_secant(a,b);
    if (!std::isfinite(secant) || !(secant>0.))
        throw std::invalid_argument("Nonlinear thermal enthalpy secant must be finite and positive.");
    return secant;
}

NonlinearHeatStorageAudit3D audit_storage(
    const TetrahedralMesh3D& mesh,const std::vector<double>& old,
    const std::vector<double>& next,const NonlinearHeatMaterial3D& material,
    const TransientHeatStepDiagnostics3D& ledger,NonlinearHeatAuditQuadrature3D rule
) {
    using Points=std::span<const detail::EnthalpyQuadraturePoint3D>;
    const auto quadrature=rule==NonlinearHeatAuditQuadrature3D::Gauss8
        ? Points{detail::enthalpy_audit_gauss8_3d} : Points{detail::enthalpy_quadrature_3d};
    // Integrate H(T_next)-H(T_old) without forming either large absolute
    // enthalpy. Preserve small changes by interpolating nodal increments.
    long double integral=0.;
    for (std::size_t e=0; e<mesh.elements.size(); ++e) {
        const auto& ids=mesh.elements[e];
        const auto jacobian=std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(mesh,e)
                                   .signed_jacobian_determinant);
        const auto origin=static_cast<long double>(old[ids[0]]);
        std::array<long double,4> old_offsets{}, delta{};
        for (std::size_t j=0; j<4; ++j) {
            old_offsets[j]=static_cast<long double>(old[ids[j]])-origin;
            delta[j]=static_cast<long double>(next[ids[j]])-old[ids[j]];
        }
        long double local=0.;
        for (const auto& q:quadrature) {
            long double t=origin, dt=0.;
            for (std::size_t j=0; j<4; ++j) {
                t+=q.basis[j]*old_offsets[j];
                dt+=q.basis[j]*delta[j];
            }
            const auto a=static_cast<double>(t), b=static_cast<double>(t+dt);
            if (!std::isfinite(a) || !std::isfinite(b))
                throw std::overflow_error("Nonlinear thermal audit temperature is out of range.");
            if (dt!=0.) local+=q.weight*dt*valid_secant(material,a,b);
        }
        integral+=jacobian*local;
    }
    const long double residual=integral-ledger.source_energy-ledger.neumann_energy-
                               ledger.robin_energy-ledger.dirichlet_energy;
    const auto storage=static_cast<double>(integral), defect=static_cast<double>(residual);
    if (!std::isfinite(storage) || !std::isfinite(defect))
        throw std::overflow_error("Nonlinear thermal storage audit is out of range.");
    return {storage,defect};
}

SymmetricTensor3D average_quadratic_conductivity(const NonlinearHeatMaterial3D& material,
        const Tetrahedron3D& ids, const std::vector<double>& temperature) {
    constexpr long double large = .58541019662496845446L;
    constexpr long double small = .13819660112501051518L;
    constexpr std::array components{
        &SymmetricTensor3D::xx, &SymmetricTensor3D::yy, &SymmetricTensor3D::zz,
        &SymmetricTensor3D::xy, &SymmetricTensor3D::xz, &SymmetricTensor3D::yz};
    std::array<long double, components.size()> mean{};
    std::array<long double, 4> values{};
    for (std::size_t i=0; i<values.size(); ++i) values[i]=temperature.at(ids[i]);
    // The four points are permutations of (large, small, small, small).
    // Equal positive weights preserve SPD, but validate each physical sample
    // separately so its invalidity cannot be hidden by the mean.
    for (std::size_t i=0; i<values.size(); ++i) {
        long double sample_temperature=0.;
        for (std::size_t j=0; j<values.size(); ++j)
            sample_temperature+=(i==j ? large : small)*values[j];
        const auto t=static_cast<double>(sample_temperature);
        if (!std::isfinite(t))
            throw std::overflow_error("Nonlinear thermal conductivity temperature is out of range.");
        const auto sample=material.conductivity(t);
        validate_symmetric_tensor_3d(sample);
        for (std::size_t j=0; j<components.size(); ++j)
            mean[j]+=.25L*(sample.*components[j]);
    }
    SymmetricTensor3D result{};
    for (std::size_t j=0; j<components.size(); ++j)
        result.*components[j]=static_cast<double>(mean[j]);
    return result;
}

bool invalid_limit(const std::optional<double>& limit) {
    return limit && (!std::isfinite(*limit) || *limit<0.);
}

} // namespace

NonlinearHeatPhysicalBalanceLimitExceeded::NonlinearHeatPhysicalBalanceLimitExceeded(
    double time, NonlinearHeatStorageAudit3D audit, double limit
) : std::runtime_error("Nonlinear thermal physical storage balance exceeded its limit."),
    time_(time), audit_(audit), limit_(limit) {}

namespace {
NonlinearHeatStep3DResult solve_from_field(
    const TransientHeat3DProblem& base, const std::vector<double>& old,
    const NonlinearHeatMaterial3D& material, const NonlinearHeatStep3DOptions& options
) {
    const auto& mesh = base.diffusion.mesh;
    if (!material.conductivity || !material.enthalpy_secant || base.volumetric_capacity ||
        !base.cell_volumetric_capacity.empty() || !base.nodal_volumetric_capacity.empty() ||
        !base.cell_affine_volumetric_capacity.empty() ||
        base.time_dependent_volumetric_capacity || base.diffusion.diffusivity ||
        base.diffusion.diffusivity_tensor || !base.diffusion.cell_diffusivity.empty() ||
        !base.diffusion.cell_diffusivity_tensors.empty() ||
        base.time_dependent_diffusivity || base.time_dependent_diffusivity_tensor) {
        throw std::invalid_argument("Give the nonlinear thermal step exactly one constitutive material.");
    }
    const double end = options.start_time + options.time_step;
    if (!std::isfinite(options.start_time) || !std::isfinite(end) ||
        !(end > options.start_time) || options.max_iterations == 0 ||
        !std::isfinite(options.relaxation) || options.relaxation <= 0.0 ||
        options.relaxation > 1.0 ||
        !std::isfinite(options.absolute_tolerance_kelvin) ||
        options.absolute_tolerance_kelvin < 0.0 ||
        !std::isfinite(options.relative_tolerance) || options.relative_tolerance < 0.0 ||
        (options.absolute_tolerance_kelvin == 0.0 && options.relative_tolerance == 0.0) ||
        (options.use_certified_affine_capacity &&
         (!options.integrate_enthalpy_capacity || !material.certified_affine_secants)) ||
        invalid_limit(options.max_abs_balance_joules) ||
        invalid_limit(options.max_abs_physical_balance_joules) ||
        (options.audit_quadrature!=NonlinearHeatAuditQuadrature3D::Gauss5 &&
         options.audit_quadrature!=NonlinearHeatAuditQuadrature3D::Gauss8) ||
        (options.conductivity_quadrature!=NonlinearHeatConductivityQuadrature3D::Centroid &&
         options.conductivity_quadrature!=NonlinearHeatConductivityQuadrature3D::DegreeTwo)) {
        throw std::invalid_argument("Invalid nonlinear thermal step options.");
    }
    if (old.size() != mesh.nodes.size() ||
        !std::ranges::all_of(old, [](double t) { return std::isfinite(t); })) {
        throw std::invalid_argument("Invalid nonlinear thermal initial field.");
    }
    using Clock = std::chrono::steady_clock;
    const bool profile = options.collect_timings;
    const auto now = [profile] { return profile ? Clock::now() : Clock::time_point{}; };
    NonlinearHeatStepTimings3D timings;
    detail::TransientHeatPreparationTimings3D preparation;
    auto* const preparation_observer = profile ? &preparation : nullptr;
    const auto elapsed = [](Clock::time_point a, Clock::time_point b) {
        return std::chrono::duration<double>(b - a).count();
    };
    const auto begin = now();
    const auto finish_timings = [&]() -> std::optional<NonlinearHeatStepTimings3D> {
        if (!profile) return std::nullopt;
        timings.total_seconds = elapsed(begin, now());
        timings.inner_preparation_seconds = preparation.total_seconds;
        timings.preparation_volume_seconds = preparation.volume_loop_seconds;
        timings.preparation_sampled_capacity_seconds = preparation.sampled_capacity_seconds;
        timings.preparation_csr_finalization_seconds = preparation.csr_finalization_seconds;
        timings.preparation_affine_capacity_cells = preparation.affine_capacity_cells;
        timings.preparation_interior_capacity_cells = preparation.interior_capacity_cells;
        return timings;
    };

    auto frozen = base;
    if (&old != &base.initial_temperature) frozen.initial_temperature = old;
    if (!options.integrate_enthalpy_capacity) frozen.nodal_volumetric_capacity.resize(old.size());
    frozen.diffusion.cell_diffusivity_tensors.resize(mesh.elements.size());
    std::vector<double> iterate = old;
    TransientHeat3DOptions linear;
    linear.start_time = options.start_time;
    linear.time_step = options.time_step;
    linear.solver_options = options.solver_options;
    linear.retain_step_solutions = false;
    linear.on_step = [&](std::size_t i, double, const std::vector<double>& field) {
        // The secant must use precisely the old field that the inner
        // integrator uses. Fail rather than silently change its energy.
        if (i == 0 && field != old)
            throw std::invalid_argument("Nonlinear old field must satisfy start-time Dirichlet data.");
    };
    if (profile) {
        linear.on_step_timings = [&](std::size_t, const TransientHeatStepTimings3D& step) {
            timings.inner_linear_solve_seconds += step.linear_solve_seconds;
        };
    }
    double max_defect = 0.0;
    for (std::size_t k = 0; k < options.max_iterations; ++k) {
        const auto freezing = now();
        if (!options.integrate_enthalpy_capacity) {
            for (std::size_t i = 0; i < old.size(); ++i)
                frozen.nodal_volumetric_capacity[i]=valid_secant(material,old[i],iterate[i]);
        }
        for (std::size_t e = 0; e < mesh.elements.size(); ++e) {
            if (options.conductivity_quadrature==NonlinearHeatConductivityQuadrature3D::DegreeTwo) {
                frozen.diffusion.cell_diffusivity_tensors[e] =
                    average_quadratic_conductivity(material,mesh.elements[e],iterate);
                continue;
            }
            long double mean = 0.0L;
            for (const auto id : mesh.elements[e])
                mean += 0.25L * iterate.at(id);
            frozen.diffusion.cell_diffusivity_tensors[e] =
                material.conductivity(static_cast<double>(mean));
        }
        const auto inner = now();
        if (profile) timings.frozen_material_seconds += elapsed(freezing, inner);
        auto step = [&] {
            if (!options.integrate_enthalpy_capacity) {
                return detail::solve_frozen_transient_heat_3d(
                    frozen,linear,{},options.max_abs_balance_joules,preparation_observer);
            }
            // Cache these four local nodal values, not samples or a second
            // mesh-wide operator. The callback is used synchronously during assembly.
            std::size_t last=mesh.elements.size();
            long double origin=0.;
            std::array<long double,4> offsets{}, change{};
            detail::AffineCapacity3D affine;
            if (options.use_certified_affine_capacity) {
                affine=[&](std::size_t element) {
                    const auto& ids=mesh.elements.at(element);
                    NonlinearHeatMaterial3D::CellTemperatures a{},b{};
                    for (std::size_t j=0;j<ids.size();++j) {
                        a[j]=old[ids[j]];
                        b[j]=iterate[ids[j]];
                    }
                    return material.certified_affine_secants(a,b);
                };
            }
            return detail::solve_frozen_transient_heat_3d(
                frozen,linear,[&](std::size_t e,const std::array<long double,4>& shape) {
                    if (e!=last) {
                        const auto& ids=mesh.elements.at(e);
                        origin=old[ids[0]];
                        for (std::size_t k=0;k<4;++k) {
                            offsets[k]=static_cast<long double>(old[ids[k]])-origin;
                            change[k]=static_cast<long double>(iterate[ids[k]])-old[ids[k]];
                        }
                        last=e;
                    }
                    long double t=origin,dt=0.;
                    for (std::size_t k=0;k<4;++k) {
                        t+=shape[k]*offsets[k];
                        dt+=shape[k]*change[k];
                    }
                    const auto a=static_cast<double>(t),b=static_cast<double>(t+dt);
                    if (!std::isfinite(a) || !std::isfinite(b))
                        throw std::overflow_error("Nonlinear thermal capacity temperature is out of range.");
                    return valid_secant(material,a,b);
                },options.max_abs_balance_joules,preparation_observer,affine);
        }();
        if (profile) timings.inner_seconds += elapsed(inner, now());
        max_defect = 0.0;
        bool converged = true;
        for (std::size_t i = 0; i < iterate.size(); ++i) {
            const double defect = std::abs(step.temperature[i] - iterate[i]);
            const double scale = std::max(std::abs(step.temperature[i]), std::abs(iterate[i]));
            const double threshold = options.absolute_tolerance_kelvin + options.relative_tolerance * scale;
            if (!std::isfinite(defect) || !std::isfinite(threshold))
                throw std::overflow_error("Nonlinear thermal fixed-point test is out of range.");
            max_defect = std::max(max_defect, defect);
            converged = converged && defect <= threshold;
        }
        if (converged) {
            const auto& ledger=step.diagnostics.at(0);
            std::optional<NonlinearHeatStorageAudit3D> audit;
            if (options.audit_physical_storage || options.max_abs_physical_balance_joules) {
                const auto auditing = now();
                audit=audit_storage(mesh,old,step.temperature,material,ledger,options.audit_quadrature);
                if (profile) timings.physical_audit_seconds += elapsed(auditing, now());
                if (options.max_abs_physical_balance_joules &&
                    std::abs(audit->balance_residual_joules)>*options.max_abs_physical_balance_joules)
                    throw NonlinearHeatPhysicalBalanceLimitExceeded(
                        step.final_time,*audit,*options.max_abs_physical_balance_joules);
            }
            return {std::move(step.temperature), step.final_time, k + 1U, max_defect,
                    true,ledger,audit,finish_timings()};
        }
        for (std::size_t i = 0; i < iterate.size(); ++i)
            iterate[i] = std::lerp(iterate[i], step.temperature[i], options.relaxation);
    }
    return {old, options.start_time, options.max_iterations, max_defect, false, std::nullopt, std::nullopt, finish_timings()};
}

} // namespace

NonlinearHeatStep3DResult solve_nonlinear_heat_step_3d(
    const TransientHeat3DProblem& base, const NonlinearHeatMaterial3D& material,
    const NonlinearHeatStep3DOptions& options
) {
    return solve_from_field(base, base.initial_temperature, material, options);
}

NonlinearHeatAdaptiveTrial3D detail::try_adaptive_nonlinear_heat_from_field_3d(
    const TransientHeat3DProblem& base, const std::vector<double>& old,
    const NonlinearHeatMaterial3D& material, double tolerance,
    const NonlinearHeatStep3DOptions& options
) {
    using Status = NonlinearHeatAdaptiveStatus3D;
    const double start = options.start_time;
    const double end = start + options.time_step;
    if (!std::isfinite(start) || !std::isfinite(end) ||
        !std::isfinite(tolerance) || !(tolerance > 0.0))
        throw std::invalid_argument("Invalid adaptive nonlinear heat step options.");
    const double midpoint = std::midpoint(start, end);
    const double first_width = midpoint - start;
    const double second_width = end - midpoint;
    if (!(start < midpoint && midpoint < end) ||
        start + first_width != midpoint || midpoint + second_width != end)
        throw std::invalid_argument("Adaptive nonlinear heat step cannot represent both half-step endpoints.");

    NonlinearHeatAdaptiveTrial3D out;
    out.status = Status::NonlinearIterationLimit;
    out.time = start;
    out.suggested_time_step = 0.5 * options.time_step;
    // Use the elapsed time between representable endpoints. Otherwise
    // a requested width rounded at a large start time can compare trials
    // that advance different amounts of thermal energy.
    auto full_options = options;
    full_options.time_step = end - start;
    const auto full = solve_from_field(base, old, material, full_options);
    if (!full.converged) return out;
    auto half = options;
    half.time_step = first_width;
    auto first = solve_from_field(base, old, material, half);
    if (!first.converged) return out;
    half.start_time = midpoint;
    half.time_step = second_width;
    // Keep the same immutable mesh and boundary data for all three solves.
    auto second = solve_from_field(base, first.temperature, material, half);
    if (!second.converged) return out;

    double error = 0.0;
    for (std::size_t i = 0; i < full.temperature.size(); ++i)
        error = std::max(error, std::abs(full.temperature[i] - second.temperature[i]));
    out.estimated_error_kelvin = error;
    const double factor = error > 0.0 ? 0.9 * std::sqrt(tolerance / error) : 2.0;
    if (error > tolerance) {
        out.status = Status::TemporalError;
        out.suggested_time_step = std::max(std::numeric_limits<double>::denorm_min(),
            options.time_step * std::clamp(factor, 0.2, 0.8));
        return out;
    }
    const double growth = std::clamp(factor, 0.5, 2.0);
    out.status = Status::Accepted;
    out.time = end;
    out.suggested_time_step = options.time_step > std::numeric_limits<double>::max() / growth
        ? std::numeric_limits<double>::max() : options.time_step * growth;
    out.first_half = std::move(first);
    out.second_half = std::move(second);
    return out;
}

NonlinearHeatAdaptiveTrial3D try_adaptive_nonlinear_heat_step_3d(
    const TransientHeat3DProblem& base, const NonlinearHeatMaterial3D& material,
    double tolerance, const NonlinearHeatStep3DOptions& options
) {
    return detail::try_adaptive_nonlinear_heat_from_field_3d(
        base, base.initial_temperature, material, tolerance, options);
}

} // namespace toxal::fem
