#pragma once

#include <cstdint>
#include <vector>

namespace amr::distributed {

// Like exchange, these are ordered calls by one driver per locality. Only
// site zero receives (gather) or provides (scatter) a row per site. All
// other sites participate even if their own row is empty.
std::vector<std::vector<double>> gatherRows(std::vector<double> &&local);
std::vector<double> scatterRows(std::vector<std::vector<double>> &&rows);

// Replicate a single metadata row from site zero.
std::vector<double> broadcastRows(std::vector<double> &&row);
std::vector<std::uint32_t> broadcastRows(std::vector<std::uint32_t> &&row);

}    // namespace amr::distributed
