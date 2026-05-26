#pragma once
#include <chrono>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <algorithm>
#include <variant>
#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif

inline int mpi_rank() {
    int rank = 0;
#ifdef RAKER_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
    return rank;
}

// Shared start time for all loggers
inline std::chrono::steady_clock::time_point& log_start_time() {
    static auto t = std::chrono::steady_clock::now();
    return t;
}

// ---- Logger (rank 0 only) — for code structure / totals -------------------
class Logger {
public:
    Logger(const char* func, int line) {
        auto elapsed = std::chrono::steady_clock::now() - log_start_time();
        auto s  = std::chrono::duration_cast<std::chrono::seconds>(elapsed).count();
        int hh  = s / 3600;
        int mm  = (s % 3600) / 60;
        int ss  = s % 60;
        ss_ << "["
            << std::setfill('0') << std::setw(2) << hh << ":"
            << std::setfill('0') << std::setw(2) << mm << ":"
            << std::setfill('0') << std::setw(2) << ss << "]"
            << " [master]"
            << " [" << func << ":" << line << "] ";
    }
    ~Logger() {
        if (mpi_rank() != 0) return;
        ss_ << "\n";
        std::lock_guard<std::mutex> lk(mtx_);
        std::cout << ss_.str() << std::flush;
    }
    template<typename T>
    Logger& operator<<(const T& val) { ss_ << val; return *this; }
private:
    std::ostringstream ss_;
    static inline std::mutex mtx_;
};

#define LOG() Logger(__func__, __LINE__)

// ---- RankLogger (all ranks) — for per-rank progress ----------------------
class RankLogger {
public:
    RankLogger(int rank, int nprocs, const char* func, int line) {
        auto elapsed = std::chrono::steady_clock::now() - log_start_time();
        auto s  = std::chrono::duration_cast<std::chrono::seconds>(elapsed).count();
        int hh  = s / 3600;
        int mm  = (s % 3600) / 60;
        int ss  = s % 60;
        int w = (nprocs >= 100) ? 3 : (nprocs >= 10) ? 2 : 1;
        ss_ << "["
            << std::setfill('0') << std::setw(2) << hh << ":"
            << std::setfill('0') << std::setw(2) << mm << ":"
            << std::setfill('0') << std::setw(2) << ss << "]"
            << " [rank " << std::setfill(' ') << std::setw(w) << rank
            << "/" << nprocs << "]"
            << " [" << func << ":" << line << "] ";
    }
    ~RankLogger() {
        ss_ << "\n";
        std::lock_guard<std::mutex> lk(mtx_);
        std::cout << ss_.str() << std::flush;
    }
    template<typename T>
    RankLogger& operator<<(const T& val) { ss_ << val; return *this; }
private:
    std::ostringstream ss_;
    static inline std::mutex mtx_;
};

// RLOG(rank, nprocs) — prints from every rank with [rank X/N:line] prefix
#define RLOG(rank, nprocs) RankLogger(rank, nprocs, __func__, __LINE__)
// ---------------------------------------------------------------------------

inline void u_stop() {
    LOG() << "Program stopped.";
#ifdef RAKER_USE_MPI
    MPI_Finalize();
#endif
    std::exit(1);
}

// For logo print
inline bool u_printlogo() {

	const std::string logopath = std::string(PROJECT_SOURCE_DIR) + "/src/logo.txt";


	std::ifstream in(logopath);
	if (!in) {
		std::cerr << "failed to open: " << logopath << '\n';
		return false;
	}
	std::string line;
	while (std::getline(in, line)) {
		std::cout << line << '\n';
	}
	return true;
}


inline std::string trim(std::string s) {
    auto not_space = [](unsigned char ch){ return !std::isspace(ch); };
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), not_space));
    s.erase(std::find_if(s.rbegin(), s.rend(), not_space).base(), s.end());
    return s;
}

inline std::string tolower_copy(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c){ return std::tolower(c); });
    return s;
}

inline std::string normalize_iotype(std::string s, bool nocap) {
    auto not_space = [](unsigned char ch){ return !std::isspace(ch); };
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), not_space));
    s.erase(std::find_if(s.rbegin(), s.rend(), not_space).base(), s.end());

    if (s.size() >= 2) {
        char a = s.front(), b = s.back();
        if ((a=='"' && b=='"') || (a=='\'' && b=='\'')) {
            s = s.substr(1, s.size()-2);
        }
    }

    // To Captial letters
    if(!nocap)std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c){ return std::toupper(c); });

    return s;
}