#include "find_shock.h"
#include "cell_hash.h"
#include "ghost_cell.h"
#include <cmath>
#include <vector>
#include <algorithm>

#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif
#ifdef RAKER_USE_OMP
#include <omp.h>
#endif

static constexpr double GAMMA = 5.0 / 3.0;

// Central-difference helper: returns (f_plus - f_minus)/(2*dx), or one-sided if
// only one neighbor is valid, or 0 if neither is valid.
static inline double cdiff(double f_plus, bool valid_plus,
                           double f_minus, bool valid_minus,
                           double f_center, double dx) noexcept
{
    if (valid_plus && valid_minus)
        return (f_plus - f_minus) / (2.0 * dx);
    if (valid_plus)
        return (f_plus - f_center) / dx;
    if (valid_minus)
        return (f_center - f_minus) / dx;
    return 0.0;
}

void find_shock_com(raker::Settings &vh, cell::CellArr &cells)
{
    int myrank = 0, nprocs = 1;
#ifdef RAKER_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#endif

    const int n_cell = static_cast<int>(cells.size());
    if (n_cell == 0) return;

    // --- Structure log (master): total cell count across all ranks ---
    {
        std::int64_t nc = n_cell, total = nc;
#ifdef RAKER_USE_MPI
        MPI_Reduce(&nc, &total, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
        LOG() << "find_shock_com: " << total << " total cells";
    }

    // --- Per-rank: announce start of divV/∇T computation ---
    RLOG(myrank, nprocs) << "computing divV/∇T/S (" << n_cell << " cells)...";

    cell::CellHashMap local_map = cell::build_cell_hash(cells);

    cell::CellArr     ghost_cells;
    cell::CellHashMap ghost_map;
    cell::exchange_ghost_cells(cells, local_map, ghost_cells, ghost_map);

    // --- Structure log (master): ghost exchange summary ---
    {
        std::int64_t ng = ghost_cells.size(), total_ng = ng;
#ifdef RAKER_USE_MPI
        MPI_Reduce(&ng, &total_ng, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
        LOG() << "find_shock_com: ghost exchange done — "
              << total_ng << " cross-rank cells total";
    }

#ifdef RAKER_USE_OMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < n_cell; i++)
    {
        cell::CellSt &c = cells[i];
        const double dx = c.dx;

        cell::FaceNeighbors fn = cell::get_face_neighbors(
            c, local_map, cells, ghost_map, ghost_cells);

        c.divV =
            cdiff(fn.cells[0].vx, fn.valid[0],
                  fn.cells[1].vx, fn.valid[1], c.vx, dx) +
            cdiff(fn.cells[2].vy, fn.valid[2],
                  fn.cells[3].vy, fn.valid[3], c.vy, dx) +
            cdiff(fn.cells[4].vz, fn.valid[4],
                  fn.cells[5].vz, fn.valid[5], c.vz, dx);

        auto T = [](const cell::CellSt &s) noexcept {
            return (s.rho > 0.0) ? s.p / s.rho : 0.0;
        };
        const double Tc = T(c);
        c.T = Tc;

        c.LTx = cdiff(T(fn.cells[0]), fn.valid[0],
                      T(fn.cells[1]), fn.valid[1], Tc, dx);
        c.LTy = cdiff(T(fn.cells[2]), fn.valid[2],
                      T(fn.cells[3]), fn.valid[3], Tc, dx);
        c.LTz = cdiff(T(fn.cells[4]), fn.valid[4],
                      T(fn.cells[5]), fn.valid[5], Tc, dx);

        c.S = (c.rho > 0.0) ? c.p / std::pow(c.rho, GAMMA) : 0.0;
    }

    // --- Per-rank: done ---
    RLOG(myrank, nprocs) << "divV/∇T/S done";

    // --- Structure log (master): all ranks completed ---
    {
        int done = 1, n_done = 0;
#ifdef RAKER_USE_MPI
        MPI_Reduce(&done, &n_done, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
#else
        n_done = 1;
#endif
        LOG() << "find_shock_com: [" << n_done << "/" << nprocs << "] ranks complete";
    }
}

void find_shock(raker::Settings &vh, cell::CellArr &cells)
{
    find_shock_com(vh, cells);

    int myrank = 0, nprocs = 1;
#ifdef RAKER_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#endif

    const int n_cell = static_cast<int>(cells.size());
    if (n_cell == 0) return;

    cell::CellHashMap local_map = cell::build_cell_hash(cells);
    cell::CellArr     ghost_cells;
    cell::CellHashMap ghost_map;
    cell::exchange_ghost_cells(cells, local_map, ghost_cells, ghost_map);

    // --- Structure log (master): ghost exchange for walk ---
    {
        std::int64_t ng = ghost_cells.size(), total_ng = ng;
#ifdef RAKER_USE_MPI
        MPI_Reduce(&ng, &total_ng, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
        LOG() << "find_shock: ghost exchange done — "
              << total_ng << " cross-rank cells total";
    }

    int mlevel_local = 0;
    for (const auto &c : cells)
        mlevel_local = std::max(mlevel_local, (int)c.lv);
    int mlevel = mlevel_local;
#ifdef RAKER_USE_MPI
    MPI_Allreduce(&mlevel_local, &mlevel, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif

    LOG() << "find_shock: shock walk (mlevel=" << mlevel
          << "  levelmin=" << vh.shock_levelmin << ")";

    std::vector<double> event_mach;

    struct CRef { const cell::CellSt *ptr; int idx; };

    auto cell_at = [&](double x, double y, double z, int lv) -> CRef {
        {
            auto key = cell::pos_to_key(x, y, z, lv);
            auto it  = local_map.find(key);
            if (it != local_map.end()) return { &cells[it->second], it->second };
            auto ig  = ghost_map.find(key);
            if (ig != ghost_map.end()) return { &ghost_cells[ig->second], -1 };
        }
        if (lv > 1) {
            auto key = cell::pos_to_key(x, y, z, lv - 1);
            auto it  = local_map.find(key);
            if (it != local_map.end()) return { &cells[it->second], it->second };
            auto ig  = ghost_map.find(key);
            if (ig != ghost_map.end()) return { &ghost_cells[ig->second], -1 };
        }
        return { nullptr, -1 };
    };

    struct WalkRes {
        bool discard = false;
        bool found   = false;
        double term_T   = 0.0;
        double term_rho = 0.0;
        int    term_id  = -1;
        std::vector<int> path;
    };

    for (int jj = 0; jj <= mlevel; jj++) {
        const int target_lv = mlevel - jj;
        std::int64_t lv_cands = 0, lv_valid = 0;

        for (int ci = 0; ci < n_cell; ci++) {
            cell::CellSt &c = cells[ci];
            if ((int)c.lv != target_lv) continue;
            if (c.divV >= 0.0)          continue;
            if ((int)c.lv < vh.shock_levelmin) continue;
            lv_cands++;

            const double tmag = std::sqrt(c.LTx*c.LTx + c.LTy*c.LTy + c.LTz*c.LTz);
            if (tmag < 1e-30) continue;
            const double Tdir[3] = { c.LTx/tmag, c.LTy/tmag, c.LTz/tmag };

            auto do_walk = [&](double sign, double push0, double cold_T) -> WalkRes {
                WalkRes r;
                const cell::CellSt *cur = &cells[ci];
                double xold[3]  = { cur->x, cur->y, cur->z };
                double shock_dis = 0.0;
                double last_T    = cur->T;
                double last_rho  = cur->rho;
                int    last_lid  = ci;
                int    nsteps    = 0;

                for (int jdim = 0; jdim <= 50; jdim++) {
                    double push = push0;
                    double xnew[3];
                    while (true) {
                        const double hdx = cur->dx * 0.5;
                        xnew[0] = xold[0] + sign * Tdir[0] * hdx * push;
                        xnew[1] = xold[1] + sign * Tdir[1] * hdx * push;
                        xnew[2] = xold[2] + sign * Tdir[2] * hdx * push;
                        const int px = (int)std::floor((xnew[0] - cur->x + hdx) / cur->dx);
                        const int py = (int)std::floor((xnew[1] - cur->y + hdx) / cur->dx);
                        const int pz = (int)std::floor((xnew[2] - cur->z + hdx) / cur->dx);
                        if (px == 0 && py == 0 && pz == 0) {
                            push += 0.1;
                            if (push > 4.0) { r.discard = true; return r; }
                        } else { break; }
                    }

                    CRef nxt = cell_at(xnew[0], xnew[1], xnew[2], (int)cur->lv);
                    if (!nxt.ptr) return r;

                    if (nxt.ptr->divV < cells[ci].divV) { r.discard = true; return r; }

                    if (cold_T > 0.0 && nxt.ptr->T <= cold_T) {
                        if (nsteps < 2 || last_T <= cold_T) { r.discard = true; return r; }
                        if (!r.path.empty()) r.path.pop_back();
                        r.found    = true;
                        r.term_id  = last_lid;
                        r.term_T   = last_T;
                        r.term_rho = last_rho;
                        return r;
                    }

                    if ((nxt.ptr->T   - cur->T)   * (nxt.ptr->rho - cur->rho) <= 0.0 ||
                        nxt.ptr->divV >= 0.0) {
                        r.found    = true;
                        r.term_id  = nxt.idx;
                        r.term_T   = nxt.ptr->T;
                        r.term_rho = nxt.ptr->rho;
                        return r;
                    }

                    shock_dis += cur->dx * 0.5 * push;
                    last_T    = nxt.ptr->T;
                    last_rho  = nxt.ptr->rho;
                    if (nxt.idx >= 0) {
                        r.path.push_back(nxt.idx);
                        last_lid = nxt.idx;
                    }
                    cur = nxt.ptr;
                    xold[0] = xnew[0]; xold[1] = xnew[1]; xold[2] = xnew[2];
                    nsteps++;

                    if (shock_dis > vh.shock_set.shock_lim) { r.discard = true; return r; }
                }
                return r;
            };

            WalkRes post = do_walk(+1.0, vh.shock_set.jump_more, 0.0);
            if (post.discard || !post.found || post.path.empty()) continue;

            WalkRes pre  = do_walk(-1.0, 2.0, vh.shock_set.T_min);
            if (pre.discard || !pre.found || pre.path.empty()) continue;

            if (pre.term_T <= 0.0 || pre.term_rho <= 0.0) continue;
            const double T_ratio   = post.term_T   / pre.term_T;
            const double rho_ratio = post.term_rho / pre.term_rho;
            if (T_ratio < 1.0 || rho_ratio < 1.0) continue;

            const double a    = 16.0 * T_ratio - 14.0;
            const double Mach = std::sqrt((a + std::sqrt(a*a + 60.0)) / 10.0);
            if (Mach < 1.3 || Mach > 1e5) continue;

            const int shock_id  = static_cast<int>(event_mach.size());
            const int post_size = static_cast<int>(post.path.size());

            std::vector<int> all_path;
            all_path.reserve(1 + post.path.size() + pre.path.size());
            all_path.push_back(ci);
            for (int idx : post.path) all_path.push_back(idx);
            for (int idx : pre.path)  all_path.push_back(idx);

            for (int k = 0; k < (int)all_path.size(); k++) {
                const int sidx = all_path[k];
                cell::CellSt &sc = cells[sidx];
                if (sc.shock_par >= 0 && Mach <= event_mach[sc.shock_par]) continue;

                sc.Mach      = static_cast<cell::CP_var>(Mach);
                sc.pre_id    = pre.term_id;
                sc.post_id   = post.term_id;
                sc.shock_par = shock_id;

                if (k >= 1 && k <= post_size) {
                    const double dx = sc.x - c.x;
                    const double dy = sc.y - c.y;
                    const double dz = sc.z - c.z;
                    sc.shock_dis = static_cast<cell::CP_var>(
                        std::sqrt(dx*dx + dy*dy + dz*dz));
                }
            }
            cells[ci].shock_dis = 0.0;
            event_mach.push_back(Mach);
            lv_valid++;
        }

        // --- Per-rank: per-level results ---
        if (lv_cands > 0)
            RLOG(myrank, nprocs) << "level " << target_lv
                                 << " — candidates=" << lv_cands
                                 << "  validated="   << lv_valid;

        // --- Structure log (master): aggregated per-level totals ---
        {
            std::int64_t tot_cands = lv_cands, tot_valid = lv_valid;
#ifdef RAKER_USE_MPI
            MPI_Reduce(&lv_cands, &tot_cands, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
            MPI_Reduce(&lv_valid, &tot_valid, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
            if (tot_cands > 0)
                LOG() << "level " << target_lv
                      << " [" << nprocs << "/" << nprocs << " ranks]"
                      << " — total candidates=" << tot_cands
                      << "  validated=" << tot_valid;
        }
    }

    // --- Final totals ---
    {
        std::int64_t local_events = static_cast<std::int64_t>(event_mach.size());
        std::int64_t shock_cells  = 0;
        for (const auto &c : cells)
            if (c.shock_par >= 0) shock_cells++;

        // Per-rank summary
        RLOG(myrank, nprocs) << "shock walk done — "
                             << local_events << " events  "
                             << shock_cells  << " shock cells";

        std::int64_t total_events = local_events, total_cells = shock_cells;
#ifdef RAKER_USE_MPI
        MPI_Reduce(&local_events, &total_events, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&shock_cells,  &total_cells,  1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
        LOG() << "find_shock done [" << nprocs << "/" << nprocs << " ranks]"
              << " — " << total_events << " events  →  "
              << total_cells << " shock cells";
    }
}
