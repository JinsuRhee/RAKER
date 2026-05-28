#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <chrono>
#include <ctime>
#include <filesystem> // C++17
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

namespace raker
{

    // Create Settings structure

    struct Settings
    {
        // std::string iotype 		= "VELUGA";			  // IO type
        // std::string	simtype		= "Ramses";		  // Simulation type

        std::string out_dir = "./";
        std::string raw_dir = "./";
        std::string hdf_dir = "./";

        double box_xr[2] = {0., 1.};
        double box_yr[2] = {0., 1.};
        double box_zr[2] = {0., 1.};

        std::string out_type = "ORG";

        std::int32_t snap;

        std::int32_t shock_levelmin = 8;

        // Set by get_totcell_ramorg: Hilbert-selected + load-balanced ORG files
        std::vector<std::int32_t> ramorg_files; // selected CPU file numbers (1-indexed, global)
        std::int32_t rank_files_start = 0;      // index into ramorg_files for this rank (inclusive)
        std::int32_t rank_files_end = -1;       // index into ramorg_files for this rank (inclusive)

        // Set by get_totcell_ramhdf: Hilbert-selected + load-balanced HDF chunks
        std::vector<std::int32_t> ramhdf_chunks;      // selected chunk indices (0-indexed, 0..7999)
        std::int32_t rank_hdf_start = 0;              // index into ramhdf_chunks (inclusive)
        std::int32_t rank_hdf_end = -1;               // index into ramhdf_chunks (inclusive)
        std::vector<std::int32_t> hdf_chunk_boundary; // chunk_boundary[0..nchunks] cell offsets

        // Legacy (unused in new HDF flow — kept for potential future use)
        std::int32_t chunk_start = 0;
        std::int32_t chunk_end = 0;

        std::int32_t ncell_local = 0; // cells owned by this rank (both modes)

        // Unit related
        double unit_l = 1.0, unit_t = 1.0;

        // Shock finding related
        struct ShockSet {
            double jump_more      = 1.5;  // initial push factor for post-shock walk
            double shock_lim      = 5.0;  // max walk distance in dx units
            double T_min          = 0.0;  // cold-gas floor for pre-shock (sim units, 0=off)
            double group_mach_tol = 0.5;  // relative Mach tolerance for shock grouping
        } shock_set;
    };
}

namespace cell
{
    using CP_pos = double;
    using CP_I32 = std::int32_t;
    using CP_var = double;

    struct CellSt
    {
        CP_pos x, y, z, dx;

        CP_I32 lv;

        CP_var rho, vx, vy, vz, p, T;

        CP_var divV, S;

        CP_pos LTx, LTy, LTz;

        bool flag = false;
        bool shock_center = false;

        CP_var Mach      = -1.0;
        CP_I32 pre_id    = -1;
        CP_I32 post_id   = -1;
        CP_I32 shock_par = -1;
        CP_var shock_dis = -1.0;
    };

    using CellArr = std::vector<CellSt>;
}

#include "utilities.h"

inline void print_config(raker::Settings& vh) {
    LOG() << "//-----";
    LOG() << "// Configuration summary";
    LOG() << "//-----";
    LOG() << "  * output directory:          " << vh.out_dir;
    LOG() << "  * simulation data directory: " << vh.raw_dir;
    LOG() <<"   * Snapshot: "<<vh.snap;
    LOG() << "  * Box range (x): " << vh.box_xr[0] << " - " << vh.box_xr[1];
    LOG() << "  * Box range (y): " << vh.box_yr[0] << " - " << vh.box_yr[1];
    LOG() << "  * Box range (z): " << vh.box_zr[0] << " - " << vh.box_zr[1];
    LOG() << "  * shock_levelmin:            " << vh.shock_levelmin;
    LOG() << "  * jump_more:                 " << vh.shock_set.jump_more;
    LOG() << "  * shock_lim:                 " << vh.shock_set.shock_lim;
    LOG() << "  * T_min:                     " << vh.shock_set.T_min << " K (physical)";
    LOG() << "  * group_mach_tol:            " << vh.shock_set.group_mach_tol;
    LOG() << "//-----";
}