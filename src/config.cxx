#include "config.h"
#include "global.h"
#include "utilities.h"

bool g_load_config(const std::string &path, raker::Settings &vh)
{
  std::ifstream in(path);
  if (!in)
  {
    LOG() << "config open failed: " << path << "\n";

    return false;
  }

  std::string line;
  int lineno = 0;
  while (std::getline(in, line))
  {
    ++lineno;
    auto pos_hash = line.find('#');
    auto pos_semi = line.find(';');
    auto pos_sl = line.find("//");
    size_t cut = std::min({pos_hash, pos_semi, pos_sl,
                           std::string::npos});
    if (cut != std::string::npos)
      line = line.substr(0, cut);
    line = trim(line);
    if (line.empty())
      continue;

    auto eq = line.find('=');
    if (eq == std::string::npos)
    {
      std::cerr << "config: ignore line " << lineno << " (no '=')\n";
      continue;
    }

    std::string key = trim(line.substr(0, eq));
    std::string val = trim(line.substr(eq + 1));
    auto lkey = tolower_copy(key);

    // PATH settings
    if (lkey == "out_dir")
      vh.out_dir = normalize_iotype(val, true);
    else if (lkey == "raw_dir")
      vh.raw_dir = normalize_iotype(val, true);
    else if (lkey == "hdf_dir")
      vh.hdf_dir = normalize_iotype(val, true);

    // Other settings
    else if (lkey == "out_type")
      vh.out_type = normalize_iotype(val, false);
    else if (lkey == "snap")
      vh.snap = std::stod(val);
    else if (lkey == "shock_levelmin")
      vh.shock_levelmin = std::stod(val);
    else if (lkey == "t_min")
      vh.shock_set.T_min = std::stod(val);
    else if (lkey == "group_mach_tol")
      vh.shock_set.group_mach_tol = std::stod(val);
    // Box settings
    else if (lkey == "xmin")
      vh.box_xr[0] = std::stod(val);
    else if (lkey == "xmax")
      vh.box_xr[1] = std::stod(val);
    else if (lkey == "ymin")
      vh.box_yr[0] = std::stod(val);
    else if (lkey == "ymax")
      vh.box_yr[1] = std::stod(val);
    else if (lkey == "zmin")
      vh.box_zr[0] = std::stod(val);
    else if (lkey == "zmax")
      vh.box_zr[1] = std::stod(val);

    else
    {
      std::cerr << "config: unknown key '" << key << "' at line " << lineno << "\n";
    }
  }

  return true;
}