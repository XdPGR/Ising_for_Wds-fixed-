#pragma once
#include <fstream>
#include <string>
#include <vector>
#include <sstream>
#include "spin.h"
#include "config.h"
#include "output_data.h"

class Data_work {
public:
    static void update_output_data(spin const *const *const sp, output_data &data);
    static void update_output_data(spin const *const *const sp, double E_total, long long M_total, output_data &data);
    static void data_output(std::vector<output_data>* data_for_file, double Tval);
    static void close();
    static std::string summary_path();
    static void reset_summary();
};
