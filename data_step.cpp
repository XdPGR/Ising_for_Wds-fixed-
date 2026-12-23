#include "data_step.h"
#include "config.h"
#include <cmath>

double get_magnetization(spin** lattice) {
    double sum = 0.0;
    for (int i = 0; i < L; ++i) {
        for (int j = 0; j < L; ++j) {
            sum += lattice[i][j].z;
        }
    }
    return sum / static_cast<double>(L * L);
}

double get_abs_magnetization(spin** lattice) {
    return std::abs(get_magnetization(lattice));
}

double get_sqr_magnetization(spin** lattice) {
    double m = get_magnetization(lattice);
    return m * m;
}

double get_energy_two_spin(const spin& sp_1, const spin& sp_2) {
    return -J * (sp_1.z * sp_2.z);
}

double get_energy_neighbors(spin const *const *const sp, int const& i, int const& j) noexcept {
    double energy = 0.0;
    energy += get_energy_two_spin(sp[i][j], sp[(i - 1 + L) % L][j]);
    energy += get_energy_two_spin(sp[i][j], sp[(i + 1) % L][j]);
    energy += get_energy_two_spin(sp[i][j], sp[i][(j - 1 + L) % L]);
    energy += get_energy_two_spin(sp[i][j], sp[i][(j + 1) % L]);
    return energy;
}

double get_total_energy(spin const *const *const sp) {
    double total_energy = 0.0;
    for (int i = 0; i < L; ++i) {
        for (int j = 0; j < L; ++j) {
            total_energy += get_energy_neighbors(sp, i, j);
        }
    }
    return total_energy / 2.0;
}
