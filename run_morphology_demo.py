import numpy as np
from scipy import ndimage, spatial
from scipy.optimize import least_squares
import matplotlib.pyplot as plt


# ==========================================
# 1. 本地轻量网格与几何构造器 (替代 jLM)
# ==========================================
class RegionBuilder:
    def __init__(self, grid_shape=(64, 64, 128)):
        self.grid_shape = grid_shape
        self.se26 = ndimage.generate_binary_structure(rank=3, connectivity=3)

    def ellipsoid(self, radius, center):
        x, y, z = np.indices(self.grid_shape)
        rx, ry, rz = (radius, radius, radius) if np.isscalar(radius) else radius
        cx, cy, cz = center
        return ((x - cx) / rx)**2 + ((y - cy) / ry)**2 + ((z - cz) / rz)**2 <= 1.0

    def dilate(self, mask, se=None):
        se = self.se26 if se is None else se
        return ndimage.binary_dilation(mask, structure=se)


class LocalParticleLattice:
    def __init__(self, grid_shape=(64, 64, 128)):
        self.site_types = np.zeros(grid_shape, dtype=np.int32)
        self.particles = {}

    def getOccupancy(self, z, y, x):
        return len(self.particles.get((x, y, z), []))

    def addParticle(self, z, y, x, part_idx):
        self.particles.setdefault((x, y, z), []).append(part_idx)

    def deleteParticle(self, z, y, x, part_idx):
        self.particles[(x, y, z)].remove(part_idx)


def move_particles_kd(region_name, lattice, new_mask, old_mask, max_occ=11):
    """KDTree 粒子重定位算法 (Stars Methods: Updating Particle Positions)"""
    new_coords = np.argwhere(new_mask)
    old_coords = np.argwhere(old_mask)
    tree = spatial.KDTree(new_coords)

    for x, y, z in old_coords:
        if not new_mask[x, y, z]:
            parts = list(lattice.particles.get((x, y, z), []))
            if not parts:
                continue
            _, idx = tree.query([x, y, z])
            nx, ny, nz = new_coords[idx]

            for p in parts:
                lattice.deleteParticle(z, y, x, p)
                if lattice.getOccupancy(nz, ny, nx) < max_occ:
                    lattice.addParticle(nz, ny, nx, p)
                else:
                    placed = False
                    k = 10
                    while not placed:
                        _, idxs = tree.query([x, y, z], k=min(k, len(new_coords)))
                        for cand_idx in idxs:
                            tx, ty, tz = new_coords[cand_idx]
                            if lattice.getOccupancy(tz, ty, tx) < max_occ:
                                lattice.addParticle(tz, ty, tx, p)
                                placed = True
                                break
                        k += 10


# ==========================================
# 2. 双球冠解析几何求解器 (Eqs. 41 & 44)
# ==========================================
def solve_overlapping_spheres(target_SA, target_V):
    """给定总表面积 SA 和恒定总体积 V，求解双球冠半径 R 和半中心距 h (单位: nm)"""
    def equations(vars):
        R, h = vars
        # 单球冠体积与面积乘以 2 = 总体积与总表面积
        V_calc = 2.0 * ((2.0 * np.pi / 3.0) * R**3 + np.pi * (R**2) * h - (np.pi / 3.0) * h**3)
        SA_calc = 4.0 * np.pi * R * (R + h)
        return [V_calc - target_V, SA_calc - target_SA]

    # 论文 STAR Methods 中的初值设定与边界约束
    res = least_squares(equations, x0=[250.0, 10.0], bounds=([150.0, 0.0], [350.0, 350.0]))
    return res.x[0], res.x[1]


# ==========================================
# 3. 完整 110 分钟细胞周期形态学模拟主循环
# ==========================================
if __name__ == "__main__":
    grid_shape = (64, 64, 128)
    center = (32, 32, 64)
    spacing = 10.0  # 10 nm 立方体网格
    builder = RegionBuilder(grid_shape)
    lattice = LocalParticleLattice(grid_shape)

    # 初始条件 (t = 0 min, R0 = 200 nm)
    R0 = 200.0
    SA0 = 4.0 * np.pi * R0**2
    V0 = (4.0 / 3.0) * np.pi * R0**3
    V_doubled = 2.0 * V0

    # 构建初始球体并撒入 400 个胞质蛋白与 400 个膜蛋白
    cyto_mask = builder.ellipsoid(radius=20, center=center)
    outer_mask = builder.dilate(cyto_mask) & ~cyto_mask
    mem_mask = builder.dilate(builder.dilate(cyto_mask)) & ~outer_mask & ~cyto_mask

    rng = np.random.default_rng(42)
    for i, (x, y, z) in enumerate(np.argwhere(cyto_mask)[rng.choice(np.sum(cyto_mask), 400)]):
        lattice.addParticle(int(z), int(y), int(x), i)
    for i, (x, y, z) in enumerate(np.argwhere(mem_mask)[rng.choice(np.sum(mem_mask), 400)], start=400):
        lattice.addParticle(int(z), int(y), int(x), i)

    # 模拟 0 -> 110 分钟 (表面积随时间非线性加速增长，复现 Figure S3B)
    times = np.linspace(0, 110, 23)  # 每 5 分钟采样一帧
    R_hist, h_hist, SA_hist = [], [], []
    snapshots = {}  # 保存关键时间点的 x=32 纵切面

    current_grid_R = 20
    for t in times:
        # 模拟代谢驱动的表面积增长 (从 1.0*SA0 增长至 ~2.1*SA0)
        SA_t = SA0 * (1.0 + 0.0065 * t + 3.2e-5 * t**2)
        R_equiv = np.sqrt(SA_t / (4.0 * np.pi))
        V_equiv = (4.0 / 3.0) * np.pi * R_equiv**3

        old_cyto, old_outer, old_mem = cyto_mask.copy(), outer_mask.copy(), mem_mask.copy()

        if V_equiv < V_doubled:
            # --- 阶段一：球形生长期 (Growth.py 逻辑) ---
            R_val, h_val = R_equiv, 0.0
            new_grid_R = int(np.round(R_val / spacing))
            if new_grid_R > current_grid_R:
                current_grid_R = new_grid_R
                cyto_mask = builder.ellipsoid(radius=current_grid_R, center=center)
                outer_mask = builder.dilate(cyto_mask) & ~cyto_mask
                mem_mask = builder.dilate(builder.dilate(cyto_mask)) & ~outer_mask & ~cyto_mask
                move_particles_kd('membrane', lattice, mem_mask, old_mem)
                move_particles_kd('outer_cytoplasm', lattice, outer_mask, old_outer)
        else:
            # --- 阶段二：对称分裂期 (Division.py 双球冠逻辑) ---
            R_val, h_val = solve_overlapping_spheres(SA_t, V_doubled)
            r_vox = R_val / spacing
            h_vox = np.rint(h_val / spacing)

            c1 = [center[0], center[1], center[2] - h_vox]
            c2 = [center[0], center[1], center[2] + h_vox]
            cyto_mask = builder.ellipsoid(r_vox, c1) | builder.ellipsoid(r_vox, c2)
            outer_mask = builder.dilate(cyto_mask) & ~cyto_mask
            mem_mask = builder.dilate(builder.dilate(cyto_mask)) & ~outer_mask & ~cyto_mask

            move_particles_kd('cytoplasm', lattice, cyto_mask, old_cyto)
            move_particles_kd('outer_cytoplasm', lattice, outer_mask, old_outer)
            move_particles_kd('membrane', lattice, mem_mask, old_mem)

        R_hist.append(R_val)
        h_hist.append(2.0 * h_val)  # 中心距 = 2*h
        SA_hist.append(SA_t / 1e5)

        if int(t) in [0, 50, 75, 95, 110]:
            slice_2d = np.zeros((64, 128))
            slice_2d[cyto_mask[32, :, :]] = 1
            slice_2d[outer_mask[32, :, :]] = 2
            slice_2d[mem_mask[32, :, :]] = 3
            snapshots[int(t)] = slice_2d

    # 验证子代细胞粒子分配 (按 z=64 分裂面统计左右两个子代细胞)
    left_cyto = sum(len([p for p in ps if p < 400]) for (x, y, z), ps in lattice.particles.items() if z < 64)
    right_cyto = sum(len([p for p in ps if p < 400]) for (x, y, z), ps in lattice.particles.items() if z >= 64)
    print(f"分裂完成! 400 个胞质粒子在两个子代细胞中的分配: 左子代 = {left_cyto}, 右子代 = {right_cyto}")

    # ==========================================
    # 4. 绘图：复现论文 Figure S3B-D 与 1A 纵切演化
    # ==========================================
    fig = plt.figure(figsize=(13, 7))
    gs = fig.add_gridspec(2, 5, height_ratios=[1, 1.1])

    # 上排：定量曲线 (Surface Area, Center-to-Center Distance 2h, Dome Radius R)
    ax1 = fig.add_subplot(gs[0, 0:2])
    ax1.plot(times, SA_hist, 'g-o', markersize=4)
    ax1.set_title('Surface Area ($10^5\\ \\mathrm{nm}^2$)')
    ax1.set_xlabel('Time (min)')

    ax2 = fig.add_subplot(gs[0, 2:4])
    ax2.plot(times, h_hist, 'r-o', markersize=4)
    ax2.set_title('Center-to-Center Distance $2h$ (nm)')
    ax2.set_xlabel('Time (min)')

    ax3 = fig.add_subplot(gs[0, 4])
    ax3.plot(times, R_hist, 'b-o', markersize=4)
    ax3.set_title('Dome Radius $R$ (nm)')
    ax3.set_xlabel('Time (min)')

    # 下排：5 个关键时间点的 x=32 纵截面形态演化 (圆球 -> 膨胀 -> 长椭球 -> 哑铃 -> 双子代)
    for idx, (t_snap, img) in enumerate(snapshots.items()):
        ax = fig.add_subplot(gs[1, idx])
        ax.imshow(img, cmap='viridis', origin='lower', aspect='equal')
        ax.set_title(f't = {t_snap} min')
        ax.set_xlabel('z (10 nm)')
        if idx == 0:
            ax.set_ylabel('y (10 nm)')

    plt.tight_layout()
    plt.show()