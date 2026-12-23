#pragma once
#include "spin.h"

double get_magnetization(spin** lattice);
double get_abs_magnetization(spin** lattice);
double get_sqr_magnetization(spin** lattice);

double get_energy_two_spin(const spin& sp_1, const spin& sp_2);
double get_energy_neighbors(spin const *const *const sp, int const& i, int const& j) noexcept;
double get_total_energy(spin const *const *const sp);
