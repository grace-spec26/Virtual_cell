#pragma once

#include <algorithm>
#include <iostream>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>
#include <angle_array.hpp>
#include <bond_array.hpp>
#include <binding_region.hpp>
#include <loop.hpp>

namespace fork_guard {

// With special_bonds angle yes, an explicit angle excludes its outer pair.
// Across a fork, the two arms without that exclusion cannot safely carry
// the large anchor interaction. LAMMPS IDs start at 1, loop indices at 0.
inline std::vector<bool> unsafe_anchors(int beads, bond_array &bonds, angle_array &angles)
{
    std::vector<std::vector<int>> neighbors(beads + 1);
    for (int i = 0; i < bonds.get_N(); ++i) {
        auto b = bonds.get_bond(i);
        if (b.type != 1) continue;
        neighbors.at(b.i).push_back(b.j);
        neighbors.at(b.j).push_back(b.i);
    }
    std::set<std::tuple<int, int, int>> excluded;
    for (int i = 0; i < angles.get_N(); ++i) {
        auto a = angles.get_angle(i);
        if (neighbors.at(a.j).size() >= 3)
            excluded.emplace(a.j, std::min(a.i, a.k), std::max(a.i, a.k));
    }
    std::vector<bool> unsafe(beads);
    for (int center = 1; center <= beads; ++center) {
        const auto &arms = neighbors[center];
        if (arms.size() < 3) continue;
        for (int a : arms) {
            for (int b : arms) {
                if (a < b && !excluded.count({center, a, b})) {
                    unsafe.at(a - 1) = true;
                    unsafe.at(b - 1) = true;
                }
            }
        }
    }
    return unsafe;
}

// Run once after all seeded draws. Keep the region, orientation and initial
// separation. Search by region position, including across the terminus.
inline void relocate(std::vector<loop> &loops, std::vector<binding_region> &regions,
                     const std::vector<bool> &unsafe, int min_dist)
{
    std::vector<int> occupied(unsafe.size());
    for (auto &l : loops) {
        ++occupied.at(l.get_a());
        ++occupied.at(l.get_h());
    }
    for (auto &l : loops) {
        const int a = l.get_a(), h = l.get_h(), d = l.get_d();
        if (!unsafe.at(a)) continue;
        auto &region = regions.at(l.get_a_region());
        const int start = region.get_reg_pos(a), n = region.get_size();
        --occupied[a];
        --occupied[h];
        bool placed = false;
        for (int step = 1; step < n && !placed; ++step) {
            for (int sign : {d, -d}) {
                int pos = start + sign * step;
                int end = pos + d * min_dist;
                if (region.get_completed()) {
                    pos = (pos % n + n) % n;
                    end = (end % n + n) % n;
                } else if (pos < 0 || pos >= n || end < 0 || end >= n) {
                    continue;
                }
                int next = region.get_mono_pos(pos), hinge = region.get_mono_pos(end);
                if (unsafe.at(next) || occupied.at(next) || occupied.at(hinge)) continue;
                l.set_a(next);
                l.set_h(hinge);
                ++occupied[next];
                ++occupied[hinge];
                std::cout << "Fork guard: " << a+1 << "-" << h+1 << " -> "
                          << next+1 << "-" << hinge+1 << std::endl;
                placed = true;
                break;
            }
        }
        if (!placed)
            throw std::runtime_error("No safe placement for fork anchor " + std::to_string(a+1));
    }
}

} // namespace fork_guard
