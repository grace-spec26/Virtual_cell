// Exercise the pinned topology generator without MPI, LAMMPS or a GPU.
#include <btree.hpp>

static bool check_angles(bool replicating)
{
    btree tree;
    btree_state state{54338, {}};
    // Archived replication state for the update loaded at 576 seconds.
    if (replicating) state.transforms.push_back({"m", 4525, 4525});
    tree.prepare_state(state);
    tree.solve_topology();

    int **angles = nullptr, *types = nullptr, count = 0;
    tree.prepare_angles(angles, types, count, 1);
    const int beads = replicating ? 63388 : 54338;
    std::vector<int> bends(beads + 1), twists(beads + 1);
    bool valid = tree.total_size() == beads;
    int junctions = 0;
    for (int i = 0; i < count; ++i) {
        const auto row = angles[i];
        for (int j = 0; j < 3; ++j)
            if (row[j] < 1 || row[j] > beads) valid = false;
        if (types[i] == 3 || types[i] == 4) ++junctions;
        if (replicating && row[1] > 54339 && row[1] < beads) {
            if (row[0] != row[1] - 1 || row[2] != row[1] + 1) valid = false;
            if (types[i] == 1) ++bends[row[1]];
            if (types[i] == 2) ++twists[row[1]];
        }
        delete[] row;
    }
    delete[] angles;
    delete[] types;
    if (replicating) {
        for (int center = 54340; center < beads; ++center) {
            if (bends[center] != 1 || twists[center] != 1) {
                std::cerr << "Expected one bend and twist centered at " << center << '\n';
                return false;
            }
        }
    }
    // Two records per bead, plus an extra bend and twist at each junction.
    return valid && count == (replicating ? 126780 : 108676)
                 && junctions == (replicating ? 8 : 0);
}

int main()
{
    if (!check_angles(false) || !check_angles(true)) {
        std::cerr << "Chromosome angle regression failed\n";
        return 1;
    }
    std::cout << "Chromosome angle regression passed\n";
}
