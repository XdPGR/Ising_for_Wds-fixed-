#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <random>
#include <filesystem>
#include <algorithm>
#include <sstream>
#include <cstdint>
#include <cstdlib>

#include "config.h"
#include "spin.h"
#include "output_data.h"
#include "data_work.h"
#include "data_step.h"

#ifdef _OPENMP
#include <omp.h>
#endif

struct FastRng {
    uint64_t s[4];

    static uint64_t splitmix64(uint64_t &x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    explicit FastRng(uint64_t seed) {
        uint64_t x = seed;
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(x);
    }

    static inline uint64_t rotl(const uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }

    inline uint64_t next() {
        const uint64_t result = rotl(s[0] + s[3], 23) + s[0];
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }

    inline double next_double() {
        return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct Neighbors {
    std::vector<int> up, down, left, right;
};

Neighbors build_neighbors(int Lval) {
    int N = Lval * Lval;
    Neighbors nb;
    nb.up.resize(N);
    nb.down.resize(N);
    nb.left.resize(N);
    nb.right.resize(N);

    for (int i = 0; i < Lval; ++i) {
        for (int j = 0; j < Lval; ++j) {
            int idx = i * Lval + j;
            nb.up[idx] = ((i - 1 + Lval) % Lval) * Lval + j;
            nb.down[idx] = ((i + 1) % Lval) * Lval + j;
            nb.left[idx] = i * Lval + ((j - 1 + Lval) % Lval);
            nb.right[idx] = i * Lval + ((j + 1) % Lval);
        }
    }
    return nb;
}

std::vector<output_data> run_temperature(double Tval, const Neighbors& nb, uint64_t seed_base) {
    const int N = L * L;
    const bool is_pow2 = (N & (N - 1)) == 0;
    const uint64_t mask = static_cast<uint64_t>(N - 1);

    std::vector<output_data> data_for_file(maxMCS);

    const double boltz4 = std::exp(-4.0 / Tval);
    const double boltz8 = std::exp(-8.0 / Tval);

    #pragma omp parallel
    {
        int tid = 0;
        #ifdef _OPENMP
        tid = omp_get_thread_num();
        #endif

        std::vector<output_data> local(maxMCS);

        #pragma omp for schedule(dynamic)
        for (int conf = 0; conf < static_configuration; ++conf) {
            FastRng rng(seed_base
                        + 0x9e3779b97f4a7c15ULL * static_cast<uint64_t>(conf + 1)
                        + static_cast<uint64_t>(tid + 1) * 1000003ULL
                        + static_cast<uint64_t>(L) * 1315423911ULL);

            spin** lattice = new spin*[L];
            for (int i = 0; i < L; ++i) {
                lattice[i] = new spin[L];
            }

            long long M_total = 0;
            if (random_init) {
                for (int i = 0; i < L; ++i) {
                    for (int j = 0; j < L; ++j) {
                        int v = (rng.next() & 1ULL) ? 1 : -1;
                        lattice[i][j].z = v;
                        M_total += v;
                    }
                }
            } else {
                for (int i = 0; i < L; ++i) {
                    for (int j = 0; j < L; ++j) {
                        lattice[i][j].z = 1;
                    }
                }
                M_total = N;
            }

            double E_total = get_total_energy(lattice);

            for (int mcs = 0; mcs < maxMCS; ++mcs) {
                for (int attempt = 0; attempt < N; ++attempt) {
                    int idx;
                    if (is_pow2) {
                        idx = static_cast<int>(rng.next() & mask);
                    } else {
                        idx = static_cast<int>(rng.next() % static_cast<uint64_t>(N));
                    }

                    int i = idx / L;
                    int j = idx % L;
                    int old_spin = lattice[i][j].z;

                    int S = lattice[nb.up[idx] / L][nb.up[idx] % L].z
                          + lattice[nb.down[idx] / L][nb.down[idx] % L].z
                          + lattice[nb.left[idx] / L][nb.left[idx] % L].z
                          + lattice[nb.right[idx] / L][nb.right[idx] % L].z;

                    int dE = 2 * J * old_spin * S;

                    bool accept = false;
                    if (dE <= 0) {
                        accept = true;
                    } else {
                        double prob;
                        if (dE == 4) prob = boltz4;
                        else if (dE == 8) prob = boltz8;
                        else prob = std::exp(-static_cast<double>(dE) / Tval);

                        if (rng.next_double() < prob) accept = true;
                    }

                    if (accept) {
                        int new_spin = -old_spin;
                        lattice[i][j].z = new_spin;
                        M_total += (new_spin - old_spin);
                        E_total += dE;
                    }
                }

                Data_work::update_output_data(lattice, E_total, M_total, local[mcs]);
            }

            for (int i = 0; i < L; ++i) delete[] lattice[i];
            delete[] lattice;
        }

        #pragma omp critical
        {
            for (int mcs = 0; mcs < maxMCS; ++mcs) {
                data_for_file[mcs].e += local[mcs].e;
                data_for_file[mcs].e2 += local[mcs].e2;
                data_for_file[mcs].magnetization += local[mcs].magnetization;
                data_for_file[mcs].abs_magnetization += local[mcs].abs_magnetization;
                data_for_file[mcs].sqr_magnetization += local[mcs].sqr_magnetization;
                data_for_file[mcs].fourth_moment += local[mcs].fourth_moment;
            }
        }
    }

    return data_for_file;
}

int main(int argc, char** argv) {
    bool no_plot = false;
    bool quick = false;
    bool reset = true;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--quick") quick = true;
        if (a == "--no-plot") no_plot = true;
        if (a == "--append") reset = false;
    }

    if (quick) {
        static_configuration = 10;
        maxMCS = 2000;
        time_termalization = 500;
        T_start = 1.8;
        T_end = 2.6;
        dT = 0.1;
    }

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need_val = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "No value for " << name << "\n";
                std::exit(1);
            }
            return argv[++i];
        };

        if (a == "--L") L = std::stoi(need_val("--L"));
        else if (a == "--maxMCS") maxMCS = std::stoi(need_val("--maxMCS"));
        else if (a == "--st") static_configuration = std::stoi(need_val("--st"));
        else if (a == "--therm") time_termalization = std::stoi(need_val("--therm"));
        else if (a == "--Tmin") T_start = std::stod(need_val("--Tmin"));
        else if (a == "--Tmax") T_end = std::stod(need_val("--Tmax"));
        else if (a == "--dT") dT = std::stod(need_val("--dT"));
        else if (a == "--J") J = std::stoi(need_val("--J"));
        else if (a == "--tag") {
            std::string t = need_val("--tag");
            run_tag = t.empty() ? "" : ("_" + t);
        }
        else if (a == "--random-init") random_init = true;
    }

    std::filesystem::create_directories("data");
    if (reset) Data_work::reset_summary();

    Neighbors nb = build_neighbors(L);
    uint64_t seed_base = 0x123456789abcdef0ULL ^ (static_cast<uint64_t>(L) << 32);

    int nT = static_cast<int>(std::llround((T_end - T_start) / dT));
    if (nT < 0) nT = 0;

    std::cout << "L=" << L << " maxMCS=" << maxMCS
              << " st=" << static_configuration
              << " therm=" << time_termalization
              << " T=" << T_start << ".." << T_end << " dT=" << dT << "\n";

    for (int k = 0; k <= nT; ++k) {
        double Tval = T_start + k * dT;
        auto data = run_temperature(Tval, nb, seed_base + static_cast<uint64_t>(k) * 1000003ULL);
        Data_work::data_output(&data, Tval);
    }

    if (!no_plot) {
#ifdef _WIN32
        int rc = std::system("python plot_graphs.py");
#else
        int rc = std::system("python3 plot_graphs.py");
#endif
        if (rc != 0) {
            std::cerr << "plot_graphs.py failed\n";
        }
    }

    return 0;
}
