// Linux/libstdc++ regression for the 400 s update loaded at 404 s.
// Exercise the driver's actual seeded placement without running LAMMPS.
#include <LAMMPS_sys.hpp>

static loop placed(int a, int h, int d)
{
    loop l(0, 0);
    l.set_a(a);
    l.set_h(h);
    l.set_d(d);
    l.set_a_bound(true);
    l.set_h_bound(true);
    return l;
}

static void check_cases()
{
    bond_array bonds;
    bonds.set_N(3);
    bonds.set_bond(0, {1, 1, 2, 5});
    bonds.set_bond(1, {2, 1, 5, 6});
    bonds.set_bond(2, {3, 1, 11, 5});
    angle_array angles;
    angles.set_N(2);
    angles.set_angle(0, {1, 3, 6, 5, 2});
    angles.set_angle(1, {2, 3, 2, 5, 11});
    auto unsafe = fork_guard::unsafe_anchors(11, bonds, angles);
    if (!unsafe[5] || !unsafe[10] || std::count(unsafe.begin(), unsafe.end(), true) != 2)
        throw std::logic_error("Wrong unshielded pair");
    bonds.set_bond(2, {3, 2, 11, 5});
    if (fork_guard::unsafe_anchors(11, bonds, angles) != std::vector<bool>(11))
        throw std::logic_error("Loop bond treated as a fork");

    std::vector<binding_region> regions;
    regions.emplace_back("m", 5, 10, 6, false, false, -1, -1);
    regions[0].prepare_idx();
    std::vector<loop> loops{placed(5, 7, 1), placed(8, 10, 1)};
    fork_guard::relocate(loops, regions, unsafe, 2);
    if (loops[0].get_a() != 7 || loops[0].get_h() != 9 ||
        loops[1].get_a() != 8 || loops[1].get_h() != 10)
        throw std::logic_error("Collision or unrelated loop changed");

    // Region order is 8,9,10,0,1,2,3,4. Reverse movement must follow that map.
    regions.clear();
    regions.emplace_back("m", 4, 8, 8, false, true, 0, 10);
    regions[0].prepare_idx();
    loops = {placed(10, 8, -1)};
    fork_guard::relocate(loops, regions, unsafe, 2);
    if (loops[0].get_a() != 0 || loops[0].get_h() != 9 || loops[0].get_d() != -1)
        throw std::logic_error("Invalid reverse placement across terminus");
    try {
        fork_guard::relocate(loops, regions, std::vector<bool>(11, true), 2);
    } catch (const std::runtime_error &) {
        return;
    }
    throw std::logic_error("Unsafe fallback when region exhausted");
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    check_cases();
    LAMMPS_sys system;
    system.read_BD_lengths(argv[1]);
    system.set_btree({54338, {{"m", 2575, 2575}}});
    system.switch_ellipsoids(false);
    system.switch_twisting_angles(false);
    system.write_data("/dev/null");
    loop_sys_params params{6, "poisson", 20, 30, 0, 500};
    system.set_loop_sys_params(params);
    system.prng_seed(823);
    system.initialize_loop_topo(103);
    auto bonds = system.get_loop_bonds();
    if (bonds.size() != 103 || bonds[0].i != 25793 || bonds[0].j != 25799) {
        std::cerr << "Unexpected seeded loop sequence\n";
        return 1;
    }
    if (bonds[62].i != 29747 || bonds[62].j != 29753) {
        std::cerr << "Expected 29747-29753, got " << bonds[62].i << "-" << bonds[62].j << '\n';
        return 1;
    }
    std::cout << "Fork anchor regression passed\n";
}
