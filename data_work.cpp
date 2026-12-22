#include "./data_work.h"

#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>


static magnetic_output_data measure_magnetization(
    spin components_for_magnetization,
    int size_of_lattice)
{
    magnetic_output_data data{};

    data.magnetization =
        static_cast<double>(components_for_magnetization.z)
        / size_of_lattice;

    data.abs_magnetization =
        std::abs(data.magnetization);

    data.sqr_magnetization =
        data.magnetization * data.magnetization;

    data.fourth_moment =
        data.sqr_magnetization * data.sqr_magnetization;

    return data;
}

void Data_work::update_output_data(
    spin const *const *const sp,
    output_data &data)
{
    spin components_for_magnetization{0};

    for (int i = 0; i < L; i++)
    {
        for (int j = 0; j < L; j++)
        {
            components_for_magnetization.z += sp[i][j].z;
        }
    }

    const magnetic_output_data mag =
        measure_magnetization(components_for_magnetization, L * L);

    data.magnetization += mag.magnetization;
    data.abs_magnetization += mag.abs_magnetization;
    data.sqr_magnetization += mag.sqr_magnetization;
    data.fourth_moment += mag.fourth_moment;
}

static void normalize_data(
    output_data &data,
    int const &count_of_steps)
{
    data.e /= count_of_steps;
    data.e2 /= count_of_steps;

    data.magnetization /= count_of_steps;
    data.abs_magnetization /= count_of_steps;
    data.sqr_magnetization /= count_of_steps;
    data.fourth_moment /= count_of_steps;
}


void Data_work::data_output(
    std::vector<output_data>* data_for_file,
    double &T)
{

    const int observations =
        static_cast<int>(data_for_file->size());


    int first_observation = time_termalization;

<<<<<<< HEAD
    if (first_observation < 0)
        first_observation = 0;

    const int time_observ =
        observations - first_observation;



    double sum_M = 0.0;
    double sum_M_abs = 0.0;
    double sum_M_sqr = 0.0;
    double sum_M_fourth = 0.0;
=======
double sum_M = 0.0;
double sum_M_2 = 0.0;
double sum_M_abs = 0.0;
double sum_M_sqr = 0.0;
double sum_M_fourth_moment = 0.0;
double sum_M_fourth_moment_average = 0.0;

int time_observ = observations - time_termalization;

for (int steps = 0; steps < observations; ++steps)
{
    //sum_e += data.e;
    if (steps > time_termalization)
    {
    sum_M += data_for_file->at(steps).magnetization;
    sum_M_abs += data_for_file->at(steps).abs_magnetization;
    sum_M_sqr += (data_for_file->at(steps).sqr_magnetization);
    sum_M_2 += (sum_M*sum_M);
    sum_M_fourth_moment += (data_for_file->at(steps).fourth_moment);
    }
}


sum_M_2 = (sum_M*sum_M)/time_observ;
sum_M_fourth_moment_average = sum_M_2*sum_M_2;
const double observ = static_cast<double>(observations);

const double e_avr = sum_e / time_observ;
//
const double M_avr = sum_M / time_observ;
const double M_abs_avr = sum_M_abs / time_observ;
const double M_sqr_avr = sum_M_sqr / time_observ;
std::cout << T << "\t" << M_avr << "\t" << (sum_M_sqr - sum_M_2)/L*L  << "\t" <<1 - sum_M_fourth_moment/(3*sum_M_fourth_moment_average) << std::endl;

>>>>>>> b1cae8ffb11409cd8ebbe6c9b9b9a63b85c24a9a


    for (int steps = 0; steps < observations; ++steps)
    {

        output_data current = data_for_file->at(steps);


        normalize_data(current, static_configuration);


        if (steps < first_observation)
            continue;

        sum_M += current.magnetization;
        sum_M_abs += current.abs_magnetization;
        sum_M_sqr += current.sqr_magnetization;
        sum_M_fourth += current.fourth_moment;
    }


    const double count =
        static_cast<double>(time_observ);

    const double M_avr =
        sum_M / count;

    const double M_abs_avr =
        sum_M_abs / count;

    const double M_sqr_avr =
        sum_M_sqr / count;

    const double M_fourth_avr =
        sum_M_fourth / count;


    const double N =
        static_cast<double>(L) * L;


    const double susceptibility =
        (N / T) * (M_sqr_avr - M_avr * M_avr);
    double binder_cumulant = 0.0;

    if (M_sqr_avr > 0.0)
    {
        binder_cumulant =
            1.0 - M_fourth_avr /
            (3.0 * M_sqr_avr * M_sqr_avr);
    }
    else
    {
        binder_cumulant =
            std::numeric_limits<double>::quiet_NaN();
    }


    std::cout
        << std::fixed << std::setprecision(10)
        << T << "\t"
        << M_avr << "\t"
        << susceptibility << "\t"
        << binder_cumulant
        << std::endl;


    std::stringstream file_name;

    file_name
        << "data/T = " << T
        << " L = " << L
        << "_st = " << static_configuration
        << ".dat";

    std::ofstream output_file(
        file_name.str(),
        std::ios_base::trunc
    );


    output_file
        << "steps\t"
        << "m\t"
        << "abs_m\t"
        << "m2\t"
        << "m4\n";

    output_file
        << std::fixed << std::setprecision(15);

    for (int steps = 0; steps < observations; ++steps)
    {
        output_data current = data_for_file->at(steps);

        normalize_data(current, static_configuration);

        output_file
            << steps << "\t"
            << current.magnetization << "\t"
            << current.abs_magnetization << "\t"
            << current.sqr_magnetization << "\t"
            << current.fourth_moment
            << "\n";
    }

    output_file.close();
}

void Data_work::close()
{
}