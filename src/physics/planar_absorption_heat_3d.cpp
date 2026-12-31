#include "toxal/physics/planar_absorption_heat_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace toxal::physics {
namespace {

using Heights = std::array<long double, 4>;

// Volume fraction below a cut. In sorted barycentric coordinates, one
// low vertex cuts off a smaller tetrahedron; two low vertices yield a
// triangular prism split into three tetrahedra. Reflect to handle three.
// Exact plane coincidences do not require division by equal heights.
long double fraction_below(const Heights& z, long double cut) {
    if (cut <= z[0]) return 0;
    if (cut >= z[3]) return 1;
    if (cut <= z[1]) {
        const auto h = cut - z[0];
        return (h / (z[1] - z[0])) * (h / (z[2] - z[0])) * (h / (z[3] - z[0]));
    }
    if (cut >= z[2]) {
        const auto h = z[3] - cut;
        return 1 - (h / (z[3] - z[0])) * (h / (z[3] - z[1])) * (h / (z[3] - z[2]));
    }
    const auto p = (cut - z[0]) / (z[2] - z[0]);
    const auto q = (cut - z[0]) / (z[3] - z[0]);
    const auto r = (cut - z[1]) / (z[2] - z[1]);
    const auto s = (cut - z[1]) / (z[3] - z[1]);
    return p*q*((z[3]-cut)/(z[3]-z[1])) +
           p*s*((z[2]-cut)/(z[2]-z[1])) + r*s;
}

using Moment = std::array<long double, 4>;

constexpr Moment basis(std::size_t i) {
    Moment v{};
    v[i] = 1;
    return v;
}

Moment edge_point(std::size_t i, std::size_t j, long double t) {
    Moment v{};
    v[i] = 1-t;
    v[j] = t;
    return v;
}

void add_tet(Moment& dst, long double fraction, const Moment& a,
             const Moment& b, const Moment& c, const Moment& d) {
    for (std::size_t i = 0; i != dst.size(); ++i)
        dst[i] += (fraction/4)*(a[i]+b[i]+c[i]+d[i]);
}

// Returns integral(lambda_i) / original tetrahedron volume. A linear
// shape integrates as the mean of its values at the clipped tet's vertices.
Moment moments_below(const Heights& z, long double cut) {
    if (cut <= z[0]) return {};
    if (cut >= z[3]) return {0.25L,0.25L,0.25L,0.25L};
    Moment m{};
    if (cut <= z[1]) {
        const auto h = cut-z[0];
        const auto u = h/(z[1]-z[0]), v = h/(z[2]-z[0]), w = h/(z[3]-z[0]);
        add_tet(m,u*v*w,basis(0),edge_point(0,1,u),edge_point(0,2,v),edge_point(0,3,w));
    } else if (cut >= z[2]) {
        const auto h = z[3]-cut;
        const auto u = h/(z[3]-z[0]), v = h/(z[3]-z[1]), w = h/(z[3]-z[2]);
        add_tet(m,u*v*w,basis(3),edge_point(3,0,u),edge_point(3,1,v),edge_point(3,2,w));
        for (auto& value : m) value = 0.25L-value;
    } else {
        const auto p = (cut-z[0])/(z[2]-z[0]), q = (cut-z[0])/(z[3]-z[0]);
        const auto r = (cut-z[1])/(z[2]-z[1]), s = (cut-z[1])/(z[3]-z[1]);
        const auto ac = edge_point(0,2,p), ad = edge_point(0,3,q);
        const auto bc = edge_point(1,2,r), bd = edge_point(1,3,s);
        add_tet(m,p*q*((z[3]-cut)/(z[3]-z[1])),basis(0),ac,ad,bd);
        add_tet(m,p*s*((z[2]-cut)/(z[2]-z[1])),basis(0),ac,bc,bd);
        add_tet(m,r*s,basis(0),basis(1),bc,bd);
    }
    return m;
}

Moment slab_moments(const Heights& z, double lo, double hi) {
    Moment a{}, b{}, result{};
    if (fraction_below(z, lo) > 0.5L) {
        const Heights reflected{-z[3],-z[2],-z[1],-z[0]};
        a = moments_below(reflected,-lo);
        b = moments_below(reflected,-hi);
        for (std::size_t i = 0; i != result.size(); ++i) result[i] = a[3-i]-b[3-i];
    } else {
        a = moments_below(z,hi);
        b = moments_below(z,lo);
        for (std::size_t i = 0; i != result.size(); ++i) result[i] = a[i]-b[i];
    }
    return result;
}

Moment checked_slab_moments(const Heights& heights, double lo, double hi,
                            long double fraction) {
    const auto m = slab_moments(heights,lo,hi);
    long double sum = 0;
    for (const auto v : m) {
        if (!std::isfinite(v) || v < 0.0L)
            throw std::range_error("Unresolved planar P1 load moment.");
        sum += v;
    }
    if (std::abs(sum - fraction) > 1e-10L*fraction)
        throw std::range_error("Planar P1 moments do not recover the overlap volume.");
    return m;
}

auto sorted_height_nodes(const fem::TetrahedralMesh3D& mesh, std::size_t eid) {
    auto nodes = mesh.elements[eid];
    std::sort(nodes.begin(), nodes.end(), [&](auto a, auto b) {
        return mesh.nodes[a].z < mesh.nodes[b].z;
    });
    Heights heights{};
    for (std::size_t i = 0; i != heights.size(); ++i) heights[i] = mesh.nodes[nodes[i]].z;
    return std::pair{nodes, heights};
}

template <class Visit>
void visit_slab_fractions(const fem::TetrahedralMesh3D& mesh,
    std::size_t id, std::span<const double> planes, Visit visit) {
    Heights z{};
    for (std::size_t i = 0; i != z.size(); ++i)
        z[i] = mesh.nodes[mesh.elements[id][i]].z;
    std::sort(z.begin(), z.end());
    if (z.front() < planes.front() || z.back() > planes.back())
        throw std::invalid_argument("thermal tetrahedron outside the optical axial interval");
    const auto right = std::upper_bound(planes.begin(), planes.end(),
                                        static_cast<double>(z.front()));
    const auto first = static_cast<std::size_t>(right - planes.begin() - 1);
    if (z.back() <= planes[first+1]) {
        visit(first, 1.0L);
        return;
    }

    const Heights reflected{-z[3], -z[2], -z[1], -z[0]};
    long double sum = 0;
    for (std::size_t slab = first; planes[slab] < z.back(); ++slab) {
        const auto lo = std::max(z.front(), static_cast<long double>(planes[slab]));
        const auto hi = std::min(z.back(), static_cast<long double>(planes[slab+1]));
        // Subtract tail fractions on the upper side rather than two nearly
        // unit CDF values. Reject, rather than silently dropping, unresolved cuts.
        const auto fraction = fraction_below(z, lo) > 0.5L
            ? fraction_below(reflected, -lo) - fraction_below(reflected, -hi)
            : fraction_below(z, hi) - fraction_below(z, lo);
        if (!std::isfinite(fraction) || fraction <= 0 || fraction > 1)
            throw std::range_error("thermal slab intersection outside numeric resolution");
        sum += fraction;
        visit(slab, fraction);
    }
    if (std::abs(sum - 1) > 2e-12L)
        throw std::range_error("thermal slab intersections do not recover tetrahedron volume");
}

PlanarAbsorptionHeat3D project(
    const fem::TetrahedralMesh3D& mesh, std::span<const double> planes,
    std::span<const double> absorptance, double flux, double area, bool nonmatching, bool assemble_p1 = false) {
    const auto count = absorptance.size();
    if (planes.empty() || count == 0 || planes.size()-1 != count ||
        !std::isfinite(flux) || flux < 0 || !std::isfinite(area) || area <= 0)
        throw std::invalid_argument("invalid planar absorption inputs");
    if (!std::isfinite(planes.front()))
        throw std::invalid_argument("nonfinite planar absorption boundary");

    PlanarAbsorptionHeat3D out;
    out.incident_W = flux*area;
    if (!std::isfinite(out.incident_W) || (flux > 0 && out.incident_W == 0))
        throw std::overflow_error("incident optical power out of range");
    out.slab_power_W.resize(count);
    std::vector<double> expected_volume(count);
    std::vector<long double> measured_volume(count);
    long double sum_fraction = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const double thickness = planes[i+1]-planes[i];
        if (!std::isfinite(thickness) || thickness <= 0 ||
            !std::isfinite(absorptance[i]) || absorptance[i] < 0 || absorptance[i] > 1)
            throw std::invalid_argument("invalid planar absorption slab");
        expected_volume[i] = area*thickness;
        if (!std::isfinite(expected_volume[i]) || expected_volume[i] <= 0)
            throw std::overflow_error("optical slab volume out of range");
        out.slab_power_W[i] = out.incident_W*absorptance[i];
        if (out.incident_W > 0 && absorptance[i] > 0 && out.slab_power_W[i] == 0)
            throw std::overflow_error("absorbed optical power out of range");
        sum_fraction += absorptance[i];
    }
    if (sum_fraction > 1.0L + 1e-8L)
        throw std::invalid_argument("planar absorption exceeds incident power");
    out.absorbed_W = static_cast<double>(out.incident_W*sum_fraction);
    if (!std::isfinite(out.absorbed_W))
        throw std::overflow_error("absorbed optical power out of range");

    mesh.validate();
    std::vector<std::size_t> slab_for_element;
    if (!nonmatching) slab_for_element.reserve(mesh.elements.size());
    for (std::size_t eid = 0; eid < mesh.elements.size(); ++eid) {
        const double volume = std::abs(fem::evaluate_tetrahedron_p1_physical_gradients_3d(
            mesh, eid).signed_jacobian_determinant)/6.0;
        if (!std::isfinite(volume) || volume <= 0)
            throw std::overflow_error("thermal tetrahedron volume out of range");
        if (nonmatching) {
            visit_slab_fractions(mesh, eid, planes, [&](auto slab, auto fraction) {
                measured_volume[slab] += fraction * volume;
            });
            continue;
        }
        const auto& element = mesh.elements[eid];
        double lo = mesh.nodes[element[0]].z, hi = lo;
        for (const auto node : element) {
            lo = std::min(lo, mesh.nodes[node].z);
            hi = std::max(hi, mesh.nodes[node].z);
        }
        const auto right = std::upper_bound(planes.begin(), planes.end(), lo);
        if (right == planes.begin() || right == planes.end() || hi > *right)
            throw std::invalid_argument("thermal tetrahedron outside a single optical slab");
        const auto slab = static_cast<std::size_t>(right-planes.begin()-1);
        measured_volume[slab] += volume;
        slab_for_element.push_back(slab);
    }

    std::vector<double> density(count);
    for (std::size_t i = 0; i < count; ++i) {
        if (std::abs(measured_volume[i] / expected_volume[i] - 1.0L) > 1e-10L)
            throw std::invalid_argument("thermal volume does not match optical slab aperture");
        // Divide by measured volume after the independent geometry check so
        // integration of the thermal source recovers the assigned slab power.
        density[i] = static_cast<double>(out.slab_power_W[i]/measured_volume[i]);
        if (!std::isfinite(density[i]) || (out.slab_power_W[i] > 0 && density[i] == 0))
            throw std::overflow_error("planar heat density out of range");
    }
    out.cell_density_W_m3.reserve(mesh.elements.size());
    if (!nonmatching) {
        for (const auto i : slab_for_element)
            out.cell_density_W_m3.push_back(density[i]);
        return out;
    }
    std::vector<long double> nodal;
    if (assemble_p1) nodal.resize(mesh.nodes.size());
    for (std::size_t eid = 0; eid < mesh.elements.size(); ++eid) {
        Heights heights{};
        auto ordered_nodes = mesh.elements[eid];
        long double volume = 0;
        if (assemble_p1) {
            const auto sorted = sorted_height_nodes(mesh,eid);
            ordered_nodes = sorted.first;
            heights = sorted.second;
            volume = std::abs(fem::evaluate_tetrahedron_p1_physical_gradients_3d(
                mesh,eid).signed_jacobian_determinant)/6.0;
        }
        long double value = 0;
        bool absorbs = false;
        visit_slab_fractions(mesh, eid, planes, [&](auto slab, auto fraction) {
            absorbs = absorbs || density[slab] > 0;
            value += fraction * density[slab];
            if (assemble_p1 && density[slab] > 0.0) {
                const auto m = checked_slab_moments(
                    heights,planes[slab],planes[slab+1],fraction);
                for (std::size_t i = 0; i != m.size(); ++i)
                    nodal[ordered_nodes[i]] += (m[i]*volume)*density[slab];
            }
        });
        if (!std::isfinite(value) || value > std::numeric_limits<double>::max())
            throw std::overflow_error("averaged planar heat density out of range");
        const auto rounded = static_cast<double>(value);
        if (absorbs && rounded == 0)
            throw std::overflow_error("averaged planar heat density underflow");
        out.cell_density_W_m3.push_back(rounded);
    }
    if (assemble_p1) {
        out.nodal_load_W.reserve(nodal.size());
        long double total = 0;
        for (const auto load : nodal) {
            if (!std::isfinite(load) || load > std::numeric_limits<double>::max())
                throw std::overflow_error("Planar P1 load overflow.");
            const auto rounded = static_cast<double>(load);
            if (load > 0 && rounded == 0)
                throw std::overflow_error("Planar P1 load underflow.");
            out.nodal_load_W.push_back(rounded);
            total += rounded;
        }
        if (!std::isfinite(total) ||
            std::abs(total-out.absorbed_W) > 1e-10L*out.absorbed_W)
            throw std::range_error("Assembled planar P1 loads do not recover optical power.");
    }
    return out;
}

} // namespace

PlanarAbsorptionHeat3D project_planar_absorption_heat_3d(
    const fem::TetrahedralMesh3D& mesh, std::span<const double> planes,
    std::span<const double> absorptance, double flux, double area) {
    return project(mesh, planes, absorptance, flux, area, false);
}

PlanarAbsorptionHeat3D project_nonmatching_planar_absorption_heat_3d(
    const fem::TetrahedralMesh3D& mesh, std::span<const double> planes,
    std::span<const double> absorptance, double flux, double area) {
    return project(mesh, planes, absorptance, flux, area, true);
}

PlanarAbsorptionHeat3D project_planar_absorption_p1_heat_3d(
    const fem::TetrahedralMesh3D& mesh, std::span<const double> planes,
    std::span<const double> absorptance, double flux, double area) {
    return project(mesh, planes, absorptance, flux, area, true, true);
}

std::vector<double> average_planar_p1_field_3d(
    const fem::TetrahedralMesh3D& mesh, std::span<const double> planes,
    std::span<const double> field, double area) {
    if (planes.size() < 2 || !std::isfinite(planes.front()) ||
        !std::isfinite(area) || area <= 0 || field.size() != mesh.nodes.size() ||
        !std::all_of(field.begin(),field.end(),[](double x){ return std::isfinite(x); }))
        throw std::invalid_argument("Invalid planar P1 field averaging inputs.");
    const auto count = planes.size()-1;
    std::vector<double> expected(count);
    for (std::size_t slab = 0; slab != count; ++slab) {
        const auto thickness = planes[slab+1]-planes[slab];
        if (!std::isfinite(thickness) || thickness <= 0)
            throw std::invalid_argument("Invalid planar P1 field slab.");
        expected[slab] = thickness*area;
        if (!std::isfinite(expected[slab]) || expected[slab] <= 0)
            throw std::overflow_error("Planar P1 field slab volume out of range.");
    }
    mesh.validate();
    std::vector<long double> volume(count), integrated(count);
    for (std::size_t eid = 0; eid != mesh.elements.size(); ++eid) {
        const auto [nodes,heights] = sorted_height_nodes(mesh,eid);
        const auto cell_volume = std::abs(fem::evaluate_tetrahedron_p1_physical_gradients_3d(
            mesh,eid).signed_jacobian_determinant)/6.0;
        if (!std::isfinite(cell_volume) || cell_volume <= 0)
            throw std::overflow_error("Thermal tetrahedron volume out of range.");
        visit_slab_fractions(mesh,eid,planes,[&](auto slab, auto fraction) {
            const auto m = checked_slab_moments(heights,planes[slab],planes[slab+1],fraction);
            volume[slab] += fraction*cell_volume;
            for (std::size_t i = 0; i != m.size(); ++i)
                integrated[slab] += (m[i]*cell_volume)*field[nodes[i]];
        });
    }
    std::vector<double> means(count);
    for (std::size_t slab = 0; slab != count; ++slab) {
        if (!std::isfinite(volume[slab]) || std::abs(volume[slab]/expected[slab]-1.0L) > 1e-10L)
            throw std::invalid_argument("Thermal volume does not match optical slab aperture.");
        means[slab] = static_cast<double>(integrated[slab]/volume[slab]);
        if (!std::isfinite(means[slab]))
            throw std::overflow_error("Planar P1 field mean exceeds numeric range.");
    }
    return means;
}

struct PlanarP1Transfer3D::Impl {
    struct Cut {
        std::size_t slab;
        long double fraction;
        Moment moments;
    };
    struct Cell {
        std::array<std::size_t,4> nodes;
        double volume;
        std::size_t start, end;
    };
    std::size_t nodes{};
    double area{};
    std::vector<Cell> cells;
    std::vector<Cut> cuts;
    std::vector<long double> volumes;
};

PlanarP1Transfer3D::PlanarP1Transfer3D(const fem::TetrahedralMesh3D& mesh,
    std::span<const double> planes, double area) {
    if (planes.size() < 2 || !std::isfinite(planes.front()) ||
        !std::isfinite(area) || area <= 0)
        throw std::invalid_argument("Invalid planar transfer geometry.");
    auto g = std::make_shared<Impl>();
    g->nodes = mesh.nodes.size();
    g->area = area;
    const auto count = planes.size()-1;
    g->volumes.resize(count);
    std::vector<double> expected(count);
    for (std::size_t slab = 0; slab != count; ++slab) {
        const auto thickness = planes[slab+1]-planes[slab];
        if (!std::isfinite(thickness) || thickness <= 0)
            throw std::invalid_argument("Invalid planar transfer slab.");
        expected[slab] = area*thickness;
        if (!std::isfinite(expected[slab]) || expected[slab] <= 0)
            throw std::overflow_error("Planar transfer slab volume out of range.");
    }
    mesh.validate();
    g->cells.reserve(mesh.elements.size());
    // Maintain original element/slab order and original rounding operations.
    for (std::size_t eid = 0; eid != mesh.elements.size(); ++eid) {
        const auto [nodes,heights] = sorted_height_nodes(mesh,eid);
        const auto volume = std::abs(fem::evaluate_tetrahedron_p1_physical_gradients_3d(
            mesh,eid).signed_jacobian_determinant)/6.0;
        if (!std::isfinite(volume) || volume <= 0)
            throw std::overflow_error("Planar transfer tetrahedron volume out of range.");
        const auto start = g->cuts.size();
        visit_slab_fractions(mesh,eid,planes,[&](auto slab, auto fraction) {
            auto m = checked_slab_moments(heights,planes[slab],planes[slab+1],fraction);
            g->volumes[slab] += fraction*volume;
            g->cuts.push_back({slab,fraction,m});
        });
        g->cells.push_back({nodes,volume,start,g->cuts.size()});
    }
    for (std::size_t slab = 0; slab != count; ++slab)
        if (!std::isfinite(g->volumes[slab]) ||
            std::abs(g->volumes[slab]/expected[slab]-1.0L) > 1e-10L)
            throw std::invalid_argument("Thermal volume does not match optical slab aperture.");
    geometry_ = std::move(g);
}

std::size_t PlanarP1Transfer3D::stored_intersections() const noexcept {
    return geometry_->cuts.size();
}

PlanarAbsorptionHeat3D PlanarP1Transfer3D::project(
    std::span<const double> absorption, double flux, bool assemble_p1) const {
    const auto& g = *geometry_;
    if (absorption.size() != g.volumes.size() || !std::isfinite(flux) || flux < 0)
        throw std::invalid_argument("Invalid cached planar absorption inputs.");
    PlanarAbsorptionHeat3D out;
    out.incident_W = flux*g.area;
    if (!std::isfinite(out.incident_W) || (flux > 0 && out.incident_W == 0))
        throw std::overflow_error("Incident optical power out of range.");
    out.slab_power_W.resize(absorption.size());
    std::vector<double> density(absorption.size());
    long double sum_fraction = 0;
    for (std::size_t i = 0; i != absorption.size(); ++i) {
        if (!std::isfinite(absorption[i]) || absorption[i] < 0 || absorption[i] > 1)
            throw std::invalid_argument("Invalid cached planar absorption slab.");
        out.slab_power_W[i] = out.incident_W*absorption[i];
        if (out.incident_W > 0 && absorption[i] > 0 && out.slab_power_W[i] == 0)
            throw std::overflow_error("Absorbed optical power out of range.");
        sum_fraction += absorption[i];
        density[i] = static_cast<double>(out.slab_power_W[i]/g.volumes[i]);
        if (!std::isfinite(density[i]) || (out.slab_power_W[i] > 0 && density[i] == 0))
            throw std::overflow_error("Planar heat density out of range.");
    }
    if (sum_fraction > 1.0L + 1e-8L)
        throw std::invalid_argument("Planar absorption exceeds incident power.");
    out.absorbed_W = static_cast<double>(out.incident_W*sum_fraction);
    if (!std::isfinite(out.absorbed_W))
        throw std::overflow_error("Absorbed optical power out of range.");
    out.cell_density_W_m3.reserve(g.cells.size());
    std::vector<long double> nodal;
    if (assemble_p1) nodal.resize(g.nodes);
    for (const auto& cell : g.cells) {
        long double value = 0;
        bool absorbs = false;
        for (auto j=cell.start; j!=cell.end; ++j) {
            const auto& cut = g.cuts[j];
            const auto q = density[cut.slab];
            absorbs = absorbs || q > 0;
            value += cut.fraction*q;
            if (assemble_p1 && q > 0)
                for (std::size_t i=0; i!=4; ++i)
                    nodal[cell.nodes[i]] += (cut.moments[i]*cell.volume)*q;
        }
        if (!std::isfinite(value) || value > std::numeric_limits<double>::max())
            throw std::overflow_error("Averaged planar heat density out of range.");
        const auto rounded=static_cast<double>(value);
        if (absorbs && rounded == 0)
            throw std::overflow_error("Averaged planar heat density underflow.");
        out.cell_density_W_m3.push_back(rounded);
    }
    if (assemble_p1) {
        out.nodal_load_W.reserve(g.nodes);
        long double total=0;
        for (auto load:nodal) {
            if (!std::isfinite(load) || load > std::numeric_limits<double>::max())
                throw std::overflow_error("Planar P1 load overflow.");
            const auto rounded=static_cast<double>(load);
            if (load > 0 && rounded == 0)
                throw std::overflow_error("Planar P1 load underflow.");
            out.nodal_load_W.push_back(rounded);
            total += rounded;
        }
        if (!std::isfinite(total) ||
            std::abs(total-out.absorbed_W) > 1e-10L*out.absorbed_W)
            throw std::range_error("Assembled planar P1 loads do not recover optical power.");
    }
    return out;
}

std::vector<double> PlanarP1Transfer3D::average(std::span<const double> field) const {
    const auto& g=*geometry_;
    if (field.size()!=g.nodes ||
        !std::all_of(field.begin(),field.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("Invalid cached planar field.");
    std::vector<long double> integrated(g.volumes.size());
    for (const auto& cell:g.cells)
        for (auto j=cell.start; j!=cell.end; ++j) {
            const auto& cut=g.cuts[j];
            for (std::size_t i=0; i!=4; ++i)
                integrated[cut.slab] += (cut.moments[i]*cell.volume)*field[cell.nodes[i]];
        }
    std::vector<double> means(g.volumes.size());
    for (std::size_t slab=0; slab!=means.size(); ++slab) {
        means[slab]=static_cast<double>(integrated[slab]/g.volumes[slab]);
        if (!std::isfinite(means[slab]))
            throw std::overflow_error("Planar P1 field mean exceeds numeric range.");
    }
    return means;
}

} // namespace toxal::physics
