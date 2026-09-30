#include "rocksolver/rocksolver.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 2 || argc > 15) return 2;
    const double dt = std::strtod(argv[1], nullptr);
    if (!(dt > 0.0)) return 2;
    int layers = argc >= 4 ? std::atoi(argv[3]) : 20;
    if (const char* zfile0 = std::getenv("TERZ_Z")) {
        std::ifstream count_in(zfile0); double v; int count = 0;
        while (count_in >> v) ++count;
        layers = count - 1;
    }
    if (layers < 1 || layers > 160) return 2;
    const double height_m = argc >= 15 ? std::strtod(argv[14], nullptr) : 20.0;
    if (!(height_m > 0.0) || !std::isfinite(height_m)) return 2;
    const bool undrained_preload = argc >= 13 && std::atoi(argv[12]) != 0;
    const double undrained_strain = -1.0e5/(5.0e8+4.0*2.0e8/3.0+4.0e9);
    std::vector<double> zcoord;
    if (const char* zfile = std::getenv("TERZ_Z")) {
        std::ifstream zin(zfile);
        double value;
        while (zin >> value) zcoord.push_back(value);
        if (zcoord.size() < 2 || zcoord.size() > 161 || std::abs(zcoord.front()) > 1e-12 ||
            std::abs(zcoord.back() - height_m) > 1e-9) return 2;
    }
    const double dz = height_m / layers;
    const double width_m = std::getenv("TERZ_W") ? std::strtod(std::getenv("TERZ_W"), nullptr) : 1.0;
    if (!(width_m > 0.0)) return 2;
    std::ostringstream mesh;
    mesh << "*NODE\n";
    for (int layer = 0; layer <= layers; ++layer) {
        const int n = 4 * layer + 1;
        const double z = zcoord.empty() ? layer * dz : zcoord[layer];
        mesh << n << ",0,0," << z << "\n"
             << n+1 << "," << width_m << ",0," << z << "\n"
             << n+2 << "," << width_m << "," << width_m << "," << z << "\n"
             << n+3 << ",0," << width_m << "," << z << "\n";
    }
    mesh << "*ELEMENT,TYPE=C3D8,ELSET=HOST\n";
    for (int layer = 0; layer < layers; ++layer) {
        const int b = 4 * layer + 1, t = b + 4;
        mesh << layer+1 << ',' << b << ',' << b+1 << ',' << b+2 << ',' << b+3
             << ',' << t << ',' << t+1 << ',' << t+2 << ',' << t+3 << '\n';
    }
    rocksolver::ModelConfig config;
    config.scenario = rocksolver::Scenario::Slope;
    config.initial_stress_x_pa = undrained_preload ?
        (5.0e8-2.0*2.0e8/3.0+4.0e9)*undrained_strain : 0.0;
    config.initial_stress_y_pa = config.initial_stress_x_pa;
    config.initial_stress_z_pa = argc >= 11 ? std::strtod(argv[10], nullptr) : 0.0;
    config.gravity_m_s2 = 0.001;
    config.material.type = rocksolver::MaterialType::Elastic;
    if (const char* mat = std::getenv("TERZ_MAT")) {
        const std::string m(mat);
        if (m == "mc") config.material.type = rocksolver::MaterialType::MohrCoulomb;
        else if (m == "smrm") config.material.type = rocksolver::MaterialType::SMRM;
    }
    config.material.density_kg_m3 = 2300.0;
    config.material.elastic_modulus_pa = 9.0*5.0e8*2.0e8/(3.0*5.0e8+2.0e8);
    config.material.poisson_ratio = (3.0*5.0e8-2.0*2.0e8)/(2.0*(3.0*5.0e8+2.0e8));
    config.solver.max_cycles = argc >= 5 ? std::atoi(argv[4]) : 30000;
    config.solver.convergence_tolerance = argc >= 6 ? std::strtod(argv[5], nullptr) : 1.0e-9;
    config.solver.damping = 0.8;
    config.solver.time_step_scale = 0.26;
    config.solver.nodal_mixed_discretization = true;
    if (const char* nmd = std::getenv("TERZ_NMD")) config.solver.nodal_mixed_discretization = std::atoi(nmd) != 0;
    config.seepage.enabled = true;
    config.seepage.transient = true;
    config.seepage.solve_mechanics = true;
    config.seepage.bidirectional_coupling = true;
    config.seepage.biot_coefficient = argc >= 9 ? std::strtod(argv[8], nullptr) : 1.0;
    config.seepage.biot_modulus_pa = 4.0e9;
    config.seepage.fluid_density_kg_m3 = 1000.0;
    config.seepage.relative_tolerance = argc >= 8 ? std::strtod(argv[7], nullptr) : 1.0e-12;
    config.seepage.coupling_relative_tolerance = argc >= 7 ? std::strtod(argv[6], nullptr) : 1.0e-5;
    config.seepage.coupling_max_iterations = 200;
    config.seepage.initial_head_m = argc >= 12 ? std::strtod(argv[11], nullptr) : 83916.0;
    config.seepage.conductivity_m_s = {{{1e-10,1e-10,1e-10,0,0,0}}};
    config.seepage.specific_storage_1_m = {1.0};
    config.seepage.duration_s = argc >= 3 ? std::strtod(argv[2], nullptr) : 20.0;
    config.seepage.time_step_s = dt;
    config.seepage.boundaries = {
        {.name="drained top", .kind=rocksolver::HydraulicBoundaryKind::PorePressure,
         .selector=rocksolver::HydraulicBoundarySelector::ZMax, .value=0.0},
        {.name="sealed base", .kind=rocksolver::HydraulicBoundaryKind::NoFlow,
         .selector=rocksolver::HydraulicBoundarySelector::ZMin},
    };
    auto model = rocksolver::import_abaqus_c3d4_text(mesh.str(), config);
    if (undrained_preload) {
        for (auto& node : model.nodes)
            node.displacement.z = undrained_strain*node.position.z;
        for (auto& zone : model.zones)
            zone.strain[2] = undrained_strain;
    }
    std::ofstream progress_file;
    if (argc >= 14) {
        progress_file.open(argv[13]);
        if (!progress_file) return 4;
        progress_file << std::setprecision(15);
        progress_file << "event,callback_count,observed_steps,estimated_time_s,near_top_p_pa,mass_error,force_ratio,cycle\n";
        progress_file.flush();
    }
    std::size_t callback_count = 0, accepted_steps = 0;
    double last_pressure = std::numeric_limits<double>::quiet_NaN();
    const auto progress = [&](const rocksolver::SolveProgress& state) {
        if (!progress_file) return;
        ++callback_count;
        const std::size_t near_top = 4 * static_cast<std::size_t>(layers - 1);
        const double pressure = model.hydraulic.nodal_pore_pressure_pa.at(near_top);
        if (!std::isfinite(last_pressure) || pressure != last_pressure) {
            if (std::isfinite(last_pressure)) ++accepted_steps;
            last_pressure = pressure;
            progress_file << "state," << callback_count << ',' << accepted_steps << ','
                          << accepted_steps * dt << ',' << pressure << ','
                          << model.hydraulic.relative_mass_balance_error << ','
                          << state.force_ratio << ',' << state.cycle << '\n';
            progress_file.flush();
        } else if (callback_count % 50000 == 0) {
            progress_file << "alive," << callback_count << ',' << accepted_steps << ','
                          << accepted_steps * dt << ',' << pressure << ','
                          << model.hydraulic.relative_mass_balance_error << ','
                          << state.force_ratio << ',' << state.cycle << '\n';
            progress_file.flush();
        }
    };
    rocksolver::RockResult result;
    try {
        result = rocksolver::solve_transient_seepage_mechanics(model, progress);
    } catch (const std::exception& error) {
        if (progress_file) {
            progress_file << "error," << callback_count << ',' << accepted_steps << ','
                          << accepted_steps * dt << ",,,," << error.what() << '\n';
            progress_file.flush();
        }
        std::cerr << error.what() << '\n';
        return 7;
    }
    if (progress_file) {
        const auto completed_steps = model.hydraulic.history.size() - 1;
        progress_file << "finished," << callback_count << ',' << completed_steps << ','
                      << model.hydraulic.history.back().time_s << ",,,,\n";
        progress_file.flush();
    }
    if (!result.converged) {
        if (progress_file) {
            progress_file << "rejected," << callback_count << ','
                          << model.hydraulic.history.size() - 1 << ','
                          << model.hydraulic.history.back().time_s
                          << ",,,," << model.hydraulic.failure_reason << '\n';
            progress_file.flush();
        }
        std::cerr << model.hydraulic.failure_reason << '\n';
        return 3;
    }
    if (argc >= 10 && !(argv[9][0] == '-' && argv[9][1] == '\0')) {
        std::ofstream output(argv[9]);
        if (!output) return 4;
        output << std::setprecision(15);
        output << "kind,time_s,z_m,p_pa,uz_m,sxx_pa,syy_pa,szz_pa,qz_m_s,mass_error\n";
        std::vector<double> targets{0.0, 2.0, 5.0, 10.0, 20.0};
        if (config.seepage.duration_s < 2.0 - 1.0e-12)
            targets.push_back(config.seepage.duration_s);
        for (const double target : targets) {
            if (target > config.seepage.duration_s + 1.0e-12) continue;
            const auto index = static_cast<std::size_t>(std::llround(target / dt));
            if (index >= model.hydraulic.history.size()) return 5;
            const auto& snapshot = model.hydraulic.history[index];
            if (std::abs(snapshot.time_s - target) > 1.0e-9) return 5;
            for (std::size_t i = 0; i < model.nodes.size(); ++i) {
                const auto& node = model.nodes[i];
                if (node.position.x == 0.0 && node.position.y == 0.0)
                    output << "node," << snapshot.time_s << ',' << node.position.z << ','
                           << snapshot.nodal_pore_pressure_pa[i] << ','
                           << snapshot.nodal_displacement_m[i].z << ",,,,,"
                           << snapshot.relative_mass_balance_error << '\n';
            }
            for (const auto& cell : model.physical_cells) {
                double z = 0.0;
                for (const auto ni : cell.nodes) z += model.nodes[ni].position.z;
                z /= static_cast<double>(cell.nodes.size());
                std::array<double, 3> stress{};
                double flow_z = 0.0, weight_sum = 0.0;
                for (const auto zi : cell.subzones) {
                    const auto& zone = model.zones[zi];
                    const double weight = zone.volume_m3 * zone.integration_weight;
                    weight_sum += weight;
                    for (int j = 0; j < 3; ++j)
                        stress[j] += weight * snapshot.zone_stress_pa[zi][j];
                    flow_z += weight * snapshot.zone_darcy_velocity_m_s[zi].z;
                }
                output << "zone," << snapshot.time_s << ',' << z << ",,,"
                       << stress[0] / weight_sum << ',' << stress[1] / weight_sum << ','
                       << stress[2] / weight_sum << ',' << flow_z / weight_sum << ','
                       << snapshot.relative_mass_balance_error << '\n';
            }
        }
        output.flush();
        return output.good() ? 0 : 6;
    }
    std::cout << std::setprecision(15);
    std::cout << "dt_s,z_m,p_pa,uz_m,mass_error\n";
    const auto& final = model.hydraulic.history.back();
    std::cerr << std::setprecision(17) << "history_size=" << model.hydraulic.history.size() << '\n';
    for (std::size_t k = model.hydraulic.history.size() > 3 ? model.hydraulic.history.size()-3 : 0;
         k < model.hydraulic.history.size(); ++k) {
        const auto& snapshot = model.hydraulic.history[k];
        std::cerr << "step=" << k << " time=" << snapshot.time_s
                  << " mass_error=" << snapshot.relative_mass_balance_error
                  << " fluid_residual=" << snapshot.relative_residual
                  << " storage_m3=" << snapshot.storage_change_m3
                  << " mechanical_storage_m3=" << snapshot.mechanical_storage_change_m3
                  << " net_outflow_m3_s=" << snapshot.net_outflow_m3_s << '\n';
    }
    for (std::size_t i = 0; i < model.nodes.size(); ++i) {
        const auto& node = model.nodes[i];
        if (node.position.x == 0.0 && node.position.y == 0.0)
            std::cout << dt << ',' << node.position.z << ','
                      << final.nodal_pore_pressure_pa[i] << ','
                      << final.nodal_displacement_m[i].z << ','
                      << final.relative_mass_balance_error << '\n';
    }
}
