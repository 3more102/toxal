#include "toxal/fem/diffusion_3d.hpp"

#include "p1_integration_3d.hpp"
#include "diffusion_nullspace.hpp"
#include "constrained_diffusion.hpp"
#include "../linalg/cg_preconditioner.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::fem {
namespace {

void prescribe(
    std::vector<std::optional<double>>& prescribed,
    const std::size_t node,
    const double value
) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument("Dirichlet values must be finite.");
    }
    if (prescribed[node].has_value()) {
        const double previous = *prescribed[node];
        const double scale = std::max({
            1.0, std::abs(previous), std::abs(value)
        });
        if (std::abs(previous - value) >
            64.0 * std::numeric_limits<double>::epsilon() * scale) {
            throw std::invalid_argument(
                "Conflicting Dirichlet values at a shared 3D vertex."
            );
        }
        return;
    }
    prescribed[node] = value;
}

} // namespace

ScalarDiffusion3DResult solve_scalar_diffusion_3d(
    const ScalarDiffusion3DProblem& problem,
    const linalg::SolverOptions& solver_options
) {
    return solve_scalar_diffusion_3d_with_assembled_load(problem, {}, solver_options);
}

namespace {

[[nodiscard]] double representable_sensitivity(long double value) {
    if (!std::isfinite(value) ||
        std::abs(value) > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::overflow_error("3D scalar diffusion sensitivity exceeds the finite range.");
    }
    return static_cast<double>(value);
}

// Element-by-element factorized operator: G has three columns for the
// differences u_i-u_0, i=1..3. Local action is G^T G in difference form
// and scatter, preserving the exact constant null mode. No 4x4 matrix.
class MatrixFreeP1Operator {
public:
    using GradientBlock = std::array<std::array<double,3>,3>;
    struct RobinFactor { BoundaryFace3D face; std::array<double,3> factor; };
    explicit MatrixFreeP1Operator(const TetrahedralMesh3D& mesh) : mesh_(mesh) {}

    void add_cell(const TetrahedronP1PhysicalGradients3D& basis, double k) {
        const double scale = std::sqrt(k) *
            (std::sqrt(std::abs(basis.signed_jacobian_determinant)) / std::sqrt(6.0));
        if (!(scale>0) || !std::isfinite(scale))
            throw std::overflow_error("Matrix-free weighted gradient scale is not representable.");
        GradientBlock g{};
        for (std::size_t a=0;a<3;++a) for (std::size_t j=0;j<3;++j) {
            g[a][j] = scale*basis.gradients[a+1][j];
            if (!std::isfinite(g[a][j]) ||
                (basis.gradients[a+1][j]!=0 && g[a][j]==0))
                throw std::overflow_error("Matrix-free weighted gradient is not representable.");
        }
        volume.push_back(g);
    }
    struct TensorCell { GradientBlock gradients; SymmetricTensor3D tensor; long double volume; };
    void add_cell(const TetrahedronP1PhysicalGradients3D& basis,const SymmetricTensor3D& k){
        validate_symmetric_tensor_3d(k);
        TensorCell c{};c.tensor=k;c.volume=std::abs(static_cast<long double>(basis.signed_jacobian_determinant))/6;
        if(!(c.volume>0)||!std::isfinite(c.volume))throw std::overflow_error("Invalid tensor cell volume.");
        for(std::size_t i=0;i<3;++i)c.gradients[i]=basis.gradients[i+1];
        tensor_volume.push_back(c);
    }
    std::size_t volume_count()const{return volume.size()+tensor_volume.size();}
    void add_robin(BoundaryFace3D face,const std::array<double,3>& shape,
                   double transfer,double weight) {
        if (transfer==0) return;
        const auto scale=std::sqrt(transfer)*std::sqrt(weight);
        if (!(scale>0) || !std::isfinite(scale))
            throw std::overflow_error("Matrix-free Robin factor is not representable.");
        RobinFactor r{face,{}};
        for (std::size_t a=0;a<3;++a)r.factor[a]=scale*shape[a];
        robin.push_back(r);
    }

    std::vector<GradientBlock> volume;
    std::vector<TensorCell> tensor_volume;
    std::vector<RobinFactor> robin;
    mutable std::size_t applications{};

    void apply(std::span<const double> input,std::span<double> output,
               const std::vector<std::optional<double>>* prescribed) const {
        ++applications;
        if(!tensor_volume.empty()){apply_tensor(input,output,prescribed);return;}
        std::fill(output.begin(),output.end(),0.);
        const auto read=[&](std::size_t i){return prescribed&&(*prescribed)[i]?0.:input[i];};
        for(std::size_t e=0;e<volume.size();++e) {
            const auto& t=mesh_.elements[e];const auto& g=volume[e];
            const auto u0=read(t[0]);
            std::array<double,3> flux{};
            for(std::size_t a=0;a<3;++a) {
                const auto d=read(t[a+1])-u0;
                for(std::size_t j=0;j<3;++j)flux[j]+=g[a][j]*d;
            }
            double sum=0.;
            for(std::size_t a=0;a<3;++a) {
                const auto y=g[a][0]*flux[0]+g[a][1]*flux[1]+g[a][2]*flux[2];
                output[t[a+1]]+=y;sum+=y;
            }
            output[t[0]]-=sum;
        }
        for(const auto& r:robin) {
            double value=0.;for(std::size_t a=0;a<3;++a)value+=r.factor[a]*read(r.face[a]);
            for(std::size_t a=0;a<3;++a)output[r.face[a]]+=r.factor[a]*value;
        }
        if(prescribed)for(std::size_t i=0;i<input.size();++i)
            if((*prescribed)[i])output[i]=input[i]; // identity rows
    }

    std::vector<double> diagonal(const std::vector<std::optional<double>>& fixed) const {
        if(!tensor_volume.empty())return tensor_diagonal(fixed);
        std::vector<double> d(mesh_.nodes.size());
        for(std::size_t e=0;e<volume.size();++e) {
            const auto& t=mesh_.elements[e];const auto& g=volume[e];std::array<double,3> sum{};
            for(std::size_t a=0;a<3;++a) {
                for(std::size_t j=0;j<3;++j)sum[j]+=g[a][j];
                d[t[a+1]]+=g[a][0]*g[a][0]+g[a][1]*g[a][1]+g[a][2]*g[a][2];
            }
            d[t[0]]+=sum[0]*sum[0]+sum[1]*sum[1]+sum[2]*sum[2];
        }
        for(const auto& r:robin)for(std::size_t a=0;a<3;++a)
            d[r.face[a]]+=r.factor[a]*r.factor[a];
        for(std::size_t i=0;i<d.size();++i) {
            if(fixed[i])d[i]=1.;
            if(!std::isfinite(d[i])||!(d[i]>0))
                throw std::overflow_error("Matrix-free diagonal is not finite and positive.");
        }
        return d;
    }
private:
    static double narrow(long double value){
        if(!std::isfinite(value)||std::abs(value)>std::numeric_limits<double>::max())
            throw std::overflow_error("Matrix-free tensor action or diagonal exceeds finite binary64 range.");
        return static_cast<double>(value);
    }
    using Wide3 = std::array<long double,3>;
    // Neumaier accumulation of three products including FMA product errors.
    // This improves cancellation within the available long-double range;
    // it is not an exact multiword dot or a guarantee of component accuracy.
    static long double dot3(const Wide3& a,const Wide3& b){
        const Wide3 product{a[0]*b[0],a[1]*b[1],a[2]*b[2]};
        const long double plain=(product[0]+product[1])+product[2];
        const long double magnitude=std::abs(product[0])+std::abs(product[1])+std::abs(product[2]);
        // A wide fast path avoids software extended-precision FMA when the
        // sum is not strongly cancelled. The fallback handles opposite-sign
        // products and includes product and addition errors.
        if(magnitude==0||std::abs(plain)>=magnitude/4)return plain;
        long double sum=0,correction=0;
        for(std::size_t i=0;i<3;++i){
            const long double p=product[i],t=sum+p;
            correction+=std::fma(a[i],b[i],-p);
            correction+=std::abs(sum)>=std::abs(p)?(sum-t)+p:(p-t)+sum;
            sum=t;
        }
        return sum+correction;
    }
    static Wide3 multiply_tensor(const SymmetricTensor3D& k,const Wide3& x){
        return {dot3({k.xx,k.xy,k.xz},x),dot3({k.xy,k.yy,k.yz},x),dot3({k.xz,k.yz,k.zz},x)};
    }
    static Wide3 wide_gradient(const std::array<double,3>& g){return {g[0],g[1],g[2]};}
    void apply_tensor(std::span<const double> input,std::span<double> output,
                      const std::vector<std::optional<double>>* prescribed)const{
        using W=long double;
        // Accumulate full cell-local and nodal actions before converting to
        // binary64, so intermediate product overflow/cancellation is not
        // confused with a nonrepresentable final action.
        std::vector<W> accumulator(output.size());
        const auto read=[&](std::size_t i)->W{return prescribed&&(*prescribed)[i]?0.L:static_cast<W>(input[i]);};
        for(std::size_t e=0;e<tensor_volume.size();++e){
            const auto& t=mesh_.elements[e];const auto& cell=tensor_volume[e];
            const auto& g=cell.gradients;const W u0=read(t[0]);
            Wide3 differences{},gradient{};
            for(std::size_t a=0;a<3;++a)differences[a]=read(t[a+1])-u0;
            for(std::size_t j=0;j<3;++j)gradient[j]=dot3({g[0][j],g[1][j],g[2][j]},differences);
            const auto flux=multiply_tensor(cell.tensor,gradient);
            W sum=0;
            for(std::size_t a=0;a<3;++a){
                const W y=cell.volume*dot3(wide_gradient(g[a]),flux);
                accumulator[t[a+1]]+=y;sum+=y;
            }
            accumulator[t[0]]-=sum;
        }
        for(const auto& r:robin){
            W value=0;for(std::size_t a=0;a<3;++a)value=std::fma(static_cast<W>(r.factor[a]),read(r.face[a]),value);
            for(std::size_t a=0;a<3;++a)accumulator[r.face[a]]+=static_cast<W>(r.factor[a])*value;
        }
        for(std::size_t i=0;i<output.size();++i)
            output[i]=prescribed&&(*prescribed)[i]?input[i]:narrow(accumulator[i]);
    }
    std::vector<double> tensor_diagonal(const std::vector<std::optional<double>>& fixed)const{
        using W=long double;std::vector<W> d(mesh_.nodes.size());
        for(std::size_t e=0;e<tensor_volume.size();++e){
            const auto& t=mesh_.elements[e];const auto& cell=tensor_volume[e];const auto& g=cell.gradients;Wide3 sum{};
            auto energy=[&](const Wide3& x){
                const W value=cell.volume*dot3(x,multiply_tensor(cell.tensor,x));
                if(!std::isfinite(value)||!(value>0))throw std::overflow_error("Matrix-free tensor cell diagonal is not numerically positive.");
                return value;
            };
            for(std::size_t a=0;a<3;++a){
                for(std::size_t j=0;j<3;++j)sum[j]+=g[a][j];
                d[t[a+1]]+=energy(wide_gradient(g[a]));
            }
            d[t[0]]+=energy(sum);
        }
        for(const auto& r:robin)for(std::size_t a=0;a<3;++a)d[r.face[a]]+=static_cast<W>(r.factor[a])*r.factor[a];
        std::vector<double> result(d.size());
        for(std::size_t i=0;i<d.size();++i){
            result[i]=fixed[i]?1.:narrow(d[i]);
            if(!(result[i]>0))throw std::overflow_error("Matrix-free tensor diagonal is not representable and positive.");
        }
        return result;
    }
    const TetrahedralMesh3D& mesh_;
};

ScalarDiffusionSensitivity3DResult solve_diffusion_direct_or_adjoint(
    const ScalarDiffusion3DProblem& problem, std::span<const double> assembled_source_W,
    const linalg::SolverOptions& solver_options,
    const std::optional<std::span<const double>>& objective_weights,
    MatrixFreeDiffusion3DResult* matrix_free_result = nullptr
) {
    if (!assembled_source_W.empty() &&
        (assembled_source_W.size() != problem.mesh.nodes.size() ||
         !std::all_of(assembled_source_W.begin(), assembled_source_W.end(),
             [](double value) { return std::isfinite(value); }))) {
        throw std::invalid_argument("Assembled 3D source needs one finite load per node.");
    }
    const auto robin_rule=robin_face_quadrature_3d(problem.robin_quadrature);
    detail::ExteriorFaceAssignments3D exterior(problem.mesh);
    const std::size_t node_count = problem.mesh.nodes.size();
    detail::DiffusionNullspace nullspace(node_count, problem.mesh.elements.size(),
        [&](std::size_t e) -> std::span<const std::size_t> { return problem.mesh.elements[e]; });

    const detail::DiffusionMaterials3D materials(problem);
    if(matrix_free_result &&
       ((problem.cell_diffusivity.empty()&&problem.cell_diffusivity_tensors.empty()) ||
        (solver_options.preconditioner!=linalg::PreconditionerType::None &&
         solver_options.preconditioner!=linalg::PreconditionerType::Jacobi))) {
        throw std::invalid_argument("Matrix-free diffusion requires cellwise scalar or tensor conductivity and None or Jacobi CG.");
    }
    MatrixFreeP1Operator matrix_free(problem.mesh);
    if(matrix_free_result){
        if(problem.cell_diffusivity_tensors.empty())matrix_free.volume.reserve(problem.mesh.elements.size());
        else matrix_free.tensor_volume.reserve(problem.mesh.elements.size());
    }
    if (!problem.cell_source.empty()) {
        if (problem.cell_source.size() != problem.mesh.elements.size()) {
            throw std::invalid_argument("Cell source requires one value per tetrahedron.");
        }
        for (const double value : problem.cell_source) {
            if (!std::isfinite(value)) {
                throw std::invalid_argument("Cell source densities must be finite.");
            }
        }
    }

    std::vector<std::optional<double>> prescribed(node_count);
    std::set<std::size_t> explicit_nodes;
    for (const DirichletConstraint3D& constraint :
         problem.dirichlet_constraints) {
        if (constraint.node >= node_count) {
            throw std::out_of_range(
                "3D Dirichlet constraint references a missing vertex."
            );
        }
        if (!explicit_nodes.insert(constraint.node).second) {
            throw std::invalid_argument(
                "Duplicate explicit 3D Dirichlet vertex constraint."
            );
        }
        prescribe(prescribed, constraint.node, constraint.value);
    }

    for (const DirichletBoundaryFace3D& condition :
         problem.dirichlet_faces) {
        exterior.claim(condition.face);
        if (!condition.value) {
            throw std::invalid_argument(
                "3D Dirichlet face requires a value function."
            );
        }
        for (const std::size_t node : condition.face) {
            const Point3D& point = problem.mesh.nodes[node];
            prescribe(
                prescribed, node,
                condition.value(point.x, point.y, point.z)
            );
        }
    }

    for (const NeumannBoundaryFace3D& condition : problem.neumann_faces) {
        exterior.claim(condition.face);
        if (!condition.outward_flux) {
            throw std::invalid_argument(
                "3D Neumann face requires an outward-flux function."
            );
        }
    }

    for (const RobinBoundaryFace3D& condition : problem.robin_faces) {
        exterior.claim(condition.face);
        if (!condition.transfer_coefficient || !condition.ambient_value) {
            throw std::invalid_argument(
                "3D Robin face requires transfer and ambient functions."
            );
        }
    }

    constexpr std::size_t local_dof_count = 4U;
    // Essential Dirichlet rows are replaced by identity constraints and
    // never contribute to a free equation. Count only rows that can survive
    // constraint elimination; the element/source callbacks still run for all
    // cells, and any gauge pins selected later remain eligible here.
    std::vector<linalg::Triplet> entries;
    const auto capacity=entries.max_size();
    std::size_t volume_entry_count=0,robin_entry_count=0;
    const auto add_count=[capacity](std::size_t& total,std::size_t more) {
        if (more > capacity-total) {
            throw std::length_error("3D finite-element matrix is too large.");
        }
        total+=more;
    };
    if(!matrix_free_result)for (const auto& cell:problem.mesh.elements)
        for (const auto node:cell)
            if (!prescribed[node]) add_count(volume_entry_count,local_dof_count);
    if(!matrix_free_result)for (const auto& condition:problem.robin_faces)
        for (const auto node:condition.face)
            if (!prescribed[node]) add_count(robin_entry_count,3U*robin_rule.size());
    if (robin_entry_count > capacity-volume_entry_count) {
        throw std::length_error("3D Robin boundary matrix is too large.");
    }
    entries.reserve(volume_entry_count+robin_entry_count);

    std::vector<double> rhs(node_count, 0.0);
    if (!assembled_source_W.empty())
        std::copy(assembled_source_W.begin(), assembled_source_W.end(), rhs.begin());

    for (std::size_t element = 0;
         element < problem.mesh.elements.size();
         ++element) {
        const Tetrahedron3D& cell = problem.mesh.elements[element];
        const auto physical = evaluate_tetrahedron_p1_physical_gradients_3d(
            problem.mesh, element
        );
        const double absolute_determinant =
            std::abs(physical.signed_jacobian_determinant);
        const long double nodal_volume_weight =
            static_cast<long double>(absolute_determinant) / 24.0L;
        for (const std::size_t node : cell) {
            nullspace.add_basis_integral(node, nodal_volume_weight);
        }

        std::array<double, 4> local_rhs{};
        const double cell_source = problem.cell_source.empty() ? 0.0 : problem.cell_source[element];
        const auto source_term = [&](const Point3D& point, const auto& shape, double weight) {
                const double spatial_source = problem.source
                    ? problem.source(point.x, point.y, point.z) : 0.0;
                if (!std::isfinite(spatial_source)) {
                    throw std::invalid_argument("3D source must be finite.");
                }
                const double source = spatial_source + cell_source;
                if (!std::isfinite(source)) {
                    throw std::overflow_error("Combined 3D source density exceeds the finite range.");
                }
                for (std::size_t i = 0; i < local_dof_count; ++i) {
                    const double load = source * shape[i] * weight;
                    local_rhs[i] += load;
                    nullspace.record_load(cell[i], load);
                }
            };
        detail::P1Matrix3D local_matrix{};
        if(matrix_free_result) {
            if(problem.cell_diffusivity_tensors.empty())matrix_free.add_cell(physical,problem.cell_diffusivity[element]);
            else matrix_free.add_cell(physical,problem.cell_diffusivity_tensors[element]);
            for(const auto& q:tetrahedron_degree_two_quadrature)
                source_term(detail::simplex_point(problem.mesh,cell,q.shape),
                            q.shape,absolute_determinant*q.weight);
        } else {
            local_matrix=detail::integrate_p1_volume_3d(
                problem.mesh,cell,physical,materials.on_cell(element),source_term);
        }

        for (std::size_t i = 0; i < local_dof_count; ++i) {
            const std::size_t global_i = cell[i];
            rhs[global_i] += local_rhs[i];
            if (!std::isfinite(rhs[global_i])) {
                throw std::overflow_error(
                    "3D element load-vector accumulation overflowed."
                );
            }
            // Local stiffness has already been checked by integration.
            if (matrix_free_result || prescribed[global_i]) continue;
            for (std::size_t j = 0; j < local_dof_count; ++j) {
                entries.push_back({
                    global_i, cell[j], local_matrix[i][j]
                });
            }
        }
    }

    const auto integrate_neumann_face = [&](
        const BoundaryFace3D& face,
        const ScalarField3D& outward_flux
    ) {
        const double area_scale = detail::face_jacobian(problem.mesh, face);
        for (const auto& quadrature : triangle_face_degree_two_quadrature) {
            const auto point = detail::simplex_point(problem.mesh, face, quadrature.shape);
            const double flux = outward_flux(point.x, point.y, point.z);
            if (!std::isfinite(flux)) {
                throw std::invalid_argument(
                    "3D Neumann outward flux must be finite."
                );
            }
            const double weight = area_scale * quadrature.weight;
            for (std::size_t i = 0; i < 3U; ++i) {
                const std::size_t global_i = face[i];
                const double boundary_load =
                    flux * quadrature.shape[i] * weight;
                rhs[global_i] -= boundary_load;
                nullspace.record_load(global_i, boundary_load);
                if (!std::isfinite(rhs[global_i])) {
                    throw std::overflow_error(
                        "3D Neumann load-vector accumulation overflowed."
                    );
                }
            }
        }
    };

    const auto integrate_robin_face = [&](
        const BoundaryFace3D& face,
        const ScalarField3D& transfer_coefficient,
        const ScalarField3D& ambient_value
    ) {
        const double area_scale = detail::face_jacobian(problem.mesh, face);
        for (const auto& quadrature : robin_rule) {
            const auto point = detail::simplex_point(problem.mesh, face, quadrature.shape);
            const double transfer = transfer_coefficient(
                point.x, point.y, point.z
            );
            const double ambient = ambient_value(
                point.x, point.y, point.z
            );
            if (!std::isfinite(transfer) || transfer < 0.0) {
                throw std::invalid_argument(
                    "3D Robin transfer coefficient must be finite and nonnegative."
                );
            }
            if (transfer > 0.0) {
                nullspace.anchor(face[0]);
            }
            if (!std::isfinite(ambient)) {
                throw std::invalid_argument(
                    "3D Robin ambient value must be finite."
                );
            }
            const double ambient_load = transfer * ambient;
            if (!std::isfinite(ambient_load)) {
                throw std::overflow_error(
                    "3D Robin ambient load is non-finite."
                );
            }

            const double weight = area_scale * quadrature.weight;
            if(matrix_free_result)matrix_free.add_robin(face,quadrature.shape,transfer,weight);
            for (std::size_t i = 0; i < 3U; ++i) {
                const std::size_t global_i = face[i];
                const double boundary_load =
                    ambient_load * quadrature.shape[i] * weight;
                rhs[global_i] += boundary_load;
                nullspace.record_load(global_i, boundary_load);
                if (!std::isfinite(rhs[global_i])) {
                    throw std::overflow_error(
                        "3D Robin load-vector accumulation overflowed."
                    );
                }
                if(matrix_free_result)continue;
                for (std::size_t j = 0; j < 3U; ++j) {
                    const double value =
                        transfer * quadrature.shape[i] *
                        quadrature.shape[j] * weight;
                    if (!std::isfinite(value)) {
                        throw std::overflow_error(
                            "3D Robin matrix entry is non-finite."
                        );
                    }
                    // Still evaluate every Robin coefficient, including
                    // those on prescribed rows, before omitting storage.
                    if (!prescribed[global_i])
                        entries.push_back({global_i, face[j], value});
                }
            }
        }
    };

    for (const NeumannBoundaryFace3D& condition : problem.neumann_faces) {
        integrate_neumann_face(condition.face, condition.outward_flux);
    }

    for (const RobinBoundaryFace3D& condition : problem.robin_faces) {
        integrate_robin_face(
            condition.face,
            condition.transfer_coefficient,
            condition.ambient_value
        );
    }

    nullspace.impose_gauges(rhs, prescribed,
        problem.require_anchored_components || objective_weights.has_value());

    ScalarDiffusionSensitivity3DResult result;
    if(matrix_free_result) {
        // Lift all fixed values before the free-space solve, using the same
        // factorized operator. Prescribed rows of the correction are zero.
        std::vector<double> lift(node_count,0.), product(node_count);
        for(std::size_t i=0;i<node_count;++i)if(prescribed[i])lift[i]=*prescribed[i];
        matrix_free.apply(lift,product,nullptr);
        for(std::size_t i=0;i<node_count;++i)rhs[i]=prescribed[i]?0.:rhs[i]-product[i];
        const auto diagonal=matrix_free.diagonal(prescribed);
        struct Context { const MatrixFreeP1Operator& op; const std::vector<std::optional<double>>& fixed; };
        const Context context{matrix_free,prescribed};
        auto solver=linalg::detail::solve_cg_with_operator_action({
            node_count,&context,[](const void* c,std::span<const double> x,std::span<double> y) {
                const auto& data=*static_cast<const Context*>(c);data.op.apply(x,y,&data.fixed);
            },diagonal},rhs,solver_options);
        for(std::size_t i=0;i<node_count;++i)if(prescribed[i])solver.solution[i]=*prescribed[i];
        matrix_free_result->operator_applications=matrix_free.applications;
        matrix_free_result->stored_volume_factors=matrix_free.volume_count();
        matrix_free_result->stored_robin_factors=matrix_free.robin.size();
        result.forward={nullspace.physical_values(solver.solution),std::move(solver)};
        return result;
    }
    if (!objective_weights) {
        auto solver = detail::solve_constrained_diffusion_reduced(
            std::move(entries), std::move(rhs), prescribed, solver_options);
        result.forward = {nullspace.physical_values(solver.solution), std::move(solver)};
        return result;
    }

    // One matrix: prescribed endpoint rows are identities. Adjoint boundary
    // values must be zero, since boundary data are held fixed in dJ.
    const auto system = detail::prepare_constrained_diffusion(
        std::move(entries), std::move(rhs), prescribed);
    std::vector<double> adjoint_rhs(objective_weights->begin(), objective_weights->end());
    for (std::size_t i = 0; i < node_count; ++i) {
        if (prescribed[i]) adjoint_rhs[i] = 0.0;
    }

    linalg::CachedConjugateGradient solver;
    auto forward = solver.solve(system.matrix, system.rhs, solver_options, system.initial);
    if (!forward.converged) {
        throw std::runtime_error("3D sensitivity forward solve did not converge.");
    }
    result.adjoint = solver.solve(system.matrix, adjoint_rhs, solver_options);
    if (!result.adjoint.converged) {
        throw std::runtime_error("3D sensitivity adjoint solve did not converge.");
    }
    result.ic0_factor_builds = solver.factor_builds();
    // The anchored system has no gauge transformation.
    result.forward = {nullspace.physical_values(forward.solution), std::move(forward)};
    long double objective = 0.0L;
    for (std::size_t i = 0; i < node_count; ++i) {
        objective += static_cast<long double>((*objective_weights)[i]) *
                     result.forward.values[i];
    }
    result.objective = representable_sensitivity(objective);

    const auto cells = problem.mesh.elements.size();
    result.d_objective_d_cell_diffusivity.reserve(cells);
    result.d_objective_d_cell_source.reserve(cells);
    for (std::size_t element = 0; element < cells; ++element) {
        const auto& cell = problem.mesh.elements[element];
        const auto basis = evaluate_tetrahedron_p1_physical_gradients_3d(problem.mesh, element);
        const long double volume =
            std::abs(static_cast<long double>(basis.signed_jacobian_determinant)) / 6.0L;
        std::array<long double,3> grad_u{}, grad_lambda{};
        long double sum_lambda = 0.0L;
        // Difference form keeps a constant field exactly constant. Include
        // prescribed primal values: omitting them loses dK_fc*u_c.
        for (std::size_t a = 0; a < 4; ++a) {
            sum_lambda += result.adjoint.solution[cell[a]];
            if (a == 0) continue;
            const auto du = static_cast<long double>(result.forward.values[cell[a]]) -
                            result.forward.values[cell[0]];
            const auto dl = static_cast<long double>(result.adjoint.solution[cell[a]]) -
                            result.adjoint.solution[cell[0]];
            for (std::size_t j = 0; j < 3; ++j) {
                grad_u[j] += du * basis.gradients[a][j];
                grad_lambda[j] += dl * basis.gradients[a][j];
            }
        }
        long double product = 0;
        for (std::size_t j = 0; j < 3; ++j) product += grad_u[j] * grad_lambda[j];
        result.d_objective_d_cell_diffusivity.push_back(
            representable_sensitivity(-volume * product));
        result.d_objective_d_cell_source.push_back(
            representable_sensitivity(volume * sum_lambda / 4.0L));
    }
    return result;
}

} // namespace

ScalarDiffusion3DResult solve_scalar_diffusion_3d_with_assembled_load(
    const ScalarDiffusion3DProblem& problem, std::span<const double> assembled_source_W,
    const linalg::SolverOptions& solver_options
) {
    auto result = solve_diffusion_direct_or_adjoint(problem, assembled_source_W, solver_options, {});
    return std::move(result.forward);
}

MatrixFreeDiffusion3DResult solve_scalar_diffusion_matrix_free_3d(
    const ScalarDiffusion3DProblem& problem,const linalg::SolverOptions& solver_options,
    std::span<const double> assembled_source_W) {
    MatrixFreeDiffusion3DResult result;
    result.forward=solve_diffusion_direct_or_adjoint(problem,assembled_source_W,
                                                   solver_options,{},&result).forward;
    return result;
}

std::vector<double> apply_matrix_free_tensor_volume_3d(const TetrahedralMesh3D& mesh,
    std::span<const SymmetricTensor3D> tensors,std::span<const double> values){
    mesh.validate();
    if(tensors.size()!=mesh.elements.size()||values.size()!=mesh.nodes.size()||
       !std::all_of(values.begin(),values.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("Tensor volume action requires finite nodal values and one tensor per cell.");
    MatrixFreeP1Operator op(mesh);op.tensor_volume.reserve(tensors.size());
    for(std::size_t i=0;i<tensors.size();++i)
        op.add_cell(evaluate_tetrahedron_p1_physical_gradients_3d(mesh,i),tensors[i]);
    std::vector<double> out(values.size());op.apply(values,out,nullptr);return out;
}

ScalarDiffusionSensitivity3DResult solve_scalar_diffusion_sensitivity_3d(
    const ScalarDiffusion3DProblem& problem,
    std::span<const double> objective_weights,
    const linalg::SolverOptions& solver_options
) {
    if (objective_weights.size() != problem.mesh.nodes.size() ||
        !std::all_of(objective_weights.begin(), objective_weights.end(),
                     [](double value) { return std::isfinite(value); })) {
        throw std::invalid_argument("3D sensitivity requires one finite objective weight per node.");
    }
    if (problem.cell_diffusivity.empty() ||
        problem.cell_diffusivity.size() != problem.mesh.elements.size() ||
        problem.diffusivity || problem.diffusivity_tensor ||
        !problem.cell_diffusivity_tensors.empty()) {
        throw std::invalid_argument("3D sensitivity requires isotropic cellwise conductivity.");
    }
    return solve_diffusion_direct_or_adjoint(problem, {}, solver_options, objective_weights);
}

} // namespace toxal::fem
