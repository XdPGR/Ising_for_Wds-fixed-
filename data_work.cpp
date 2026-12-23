#include "data_work.h"
#include "data_step.h"

#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <filesystem>
#include <algorithm>
#include <limits>

static magnetic_output_data measure_magnetization(long long sum_z, int size_of_lattice) {
    magnetic_output_data data{};
    data.magnetization = static_cast<double>(sum_z) / size_of_lattice;
    data.abs_magnetization = std::abs(data.magnetization);
    data.sqr_magnetization = data.magnetization * data.magnetization;
    data.fourth_moment = data.sqr_magnetization * data.sqr_magnetization;
    return data;
}

void Data_work::update_output_data(spin const *const *const sp, output_data &data) {
    long long sum_z = 0;
    for (int i = 0; i < L; ++i) {
        for (int j = 0; j < L; ++j) {
            sum_z += sp[i][j].z;
        }
    }
    double E_total = get_total_energy(sp);
    update_output_data(sp, E_total, sum_z, data);
}

void Data_work::update_output_data(spin const *const *const sp, double E_total, long long M_total, output_data &data) {
    (void)sp;
    const int N = L * L;
    magnetic_output_data mag = measure_magnetization(M_total, N);

    data.magnetization += mag.magnetization;
    data.abs_magnetization += mag.abs_magnetization;
    data.sqr_magnetization += mag.sqr_magnetization;
    data.fourth_moment += mag.fourth_moment;

    double E = E_total / static_cast<double>(N);
    data.e += E;
    data.e2 += E * E;
}

std::string Data_work::summary_path() {
    std::ostringstream ss;
    ss << "data/summary_L" << L
       << "_M" << maxMCS
       << "_st" << static_configuration
       << run_tag << ".dat";
    return ss.str();
}

void Data_work::reset_summary() {
    std::filesystem::create_directories("data");
    std::error_code ec;
    std::filesystem::remove(summary_path(), ec);
}

void Data_work::data_output(std::vector<output_data>* data_for_file, double Tval) {
    std::filesystem::create_directories("data");
    const int observations = static_cast<int>(data_for_file->size());
    if (observations == 0) return;

    const double st = static_cast<double>(static_configuration > 0 ? static_configuration : 1);

    for (int step = 0; step < observations; ++step) {
        output_data &cur = data_for_file->at(step);
        cur.e /= st;
        cur.e2 /= st;
        cur.magnetization /= st;
        cur.abs_magnetization /= st;
        cur.sqr_magnetization /= st;
        cur.fourth_moment /= st;
    }

    std::ostringstream fname;
    fname << "data/T = " << std::fixed << std::setprecision(4) << Tval
          << " L = " << L
          << " MCS = " << maxMCS
          << "_st = " << static_configuration
          << run_tag << ".dat";

    std::ofstream out(fname.str(), std::ios_base::trunc);
    out << "steps\tm\tabs_m\tm2\tm4\n";
    out << std::fixed << std::setprecision(15);
    for (int step = 0; step < observations; ++step) {
        const output_data &cur = data_for_file->at(step);
        out << step << "\t"
            << cur.magnetization << "\t"
            << cur.abs_magnetization << "\t"
            << cur.sqr_magnetization << "\t"
            << cur.fourth_moment << "\n";
    }
    out.close();

    int first_obs = time_termalization;
    if (first_obs < 0) first_obs = 0;
    if (first_obs >= observations) first_obs = std::max(0, observations / 2);
    const int time_observ = observations - first_obs;
    if (time_observ <= 0) return;

    double sum_e = 0.0, sum_e2 = 0.0;
    double sum_M = 0.0, sum_M_abs = 0.0;
    double sum_M2 = 0.0, sum_M4 = 0.0;

    for (int step = first_obs; step < observations; ++step) {
        const output_data &cur = data_for_file->at(step);
        sum_e += cur.e;
        sum_e2 += cur.e2;
        sum_M += cur.magnetization;
        sum_M_abs += cur.abs_magnetization;
        sum_M2 += cur.sqr_magnetization;
        sum_M4 += cur.fourth_moment;
    }

    const double count = static_cast<double>(time_observ);
    const double e_avr = sum_e / count;
    const double e2_avr = sum_e2 / count;
    const double M_avr = sum_M / count;
    const double M_abs_avr = sum_M_abs / count;
    const double M2_avr = sum_M2 / count;
    const double M4_avr = sum_M4 / count;

    const std::string spath = summary_path();
    bool need_header = !std::filesystem::exists(spath) ||
                       std::filesystem::file_size(spath) == 0;

    std::ofstream summary(spath, std::ios_base::app);
    if (need_header) {
        summary << "T\tE\tE2\tM\tM_abs\tM2\tM4\n";
    }
    summary << std::fixed << std::setprecision(10)
            << Tval << "\t"
            << e_avr << "\t"
            << e2_avr << "\t"
            << M_avr << "\t"
            << M_abs_avr << "\t"
            << M2_avr << "\t"
            << M4_avr << "\n";
    summary.close();

    const double N = static_cast<double>(L) * L;
    const double chi = (N / Tval) * (M2_avr - M_avr * M_avr);
    const double U4 = (M2_avr > 0.0)
        ? (1.0 - M4_avr / (3.0 * M2_avr * M2_avr))
        : std::numeric_limits<double>::quiet_NaN();

    std::cout << std::fixed << std::setprecision(6)
              << "T=" << Tval
              << " M=" << M_avr
              << " |M|=" << M_abs_avr
              << " chi=" << chi
              << " U4=" << U4 << "\n";
}

void Data_work::close() {}
