"""GOOD setup with a stand-in block for the mount:
BA2 base + LIGO D1400377-2 post + a steel block with the mount's weight and balance point.
Saves: cad/stack_block.step (for fawkes later) and stack_block.png (a picture to check it)."""
import math
import gmsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

MM = 1e-3
INCH = 25.4 * MM
POST_D = 0.75 * INCH
POST_L = 2.625 * INCH

# ---- The block: numbers from measure_mount.py ----
MOUNT_VOL = 27972 * MM**3                                  # same volume -> same weight
COM_X, COM_Y, COM_Z = 0.27 * MM, -6.33 * MM, 85.71 * MM    # the real mount's balance point
BLOCK_W = 2 * INCH                          # width: 2", like the real mount
BLOCK_H = 2 * (COM_Z - POST_L)              # height: puts its balance point at the same height
BLOCK_T = MOUNT_VOL / (BLOCK_W * BLOCK_H)   # thickness: makes the weight match
# ---------------------------------------------------

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCScaling", MM)
occ = gmsh.model.occ

# 1. BASE (same as build_stack.py)
base = occ.importShapes("cad/BA2-Step.step")
occ.translate(base, 49.06 * MM, -12.05084 * MM, -0.57 * MM)
occ.rotate(base, 0, 0, 0, 1, 0, 0, math.pi / 2)

# 2. POST (same as build_stack.py)
post = [(3, occ.addCylinder(0, 0, 0, 0, 0, POST_L, POST_D / 2))]

# 3. BLOCK: on top of the post, centered on the real mount's balance point
block = [(3, occ.addBox(COM_X - BLOCK_T / 2, COM_Y - BLOCK_W / 2, POST_L,   # corner
                        BLOCK_T, BLOCK_W, BLOCK_H))]                        # size
print(f"Block: {BLOCK_T/MM:.1f} mm thick x {BLOCK_W/MM:.1f} mm wide x {BLOCK_H/MM:.1f} mm tall")

# 4. Glue where they touch, and label each part
occ.synchronize()
out, out_map = occ.fragment(base + post, block)
occ.synchronize()
parts = {"base": out_map[0], "post": out_map[1], "block": out_map[2]}
for i, (name, dimtags) in enumerate(parts.items(), start=1):
    gmsh.model.addPhysicalGroup(3, [t for d, t in dimtags], i, name=name)
gmsh.write("cad/stack_block.step")
print("Saved cad/stack_block.step")

# 5. Test: chop it into pieces (the step that failed with the real mount)
gmsh.option.setNumber("Mesh.MeshSizeMax", 3 * MM)
gmsh.model.mesh.generate(3)
print(f"Meshing worked: {len(gmsh.model.mesh.getNodes()[0])} points")

# 6. Picture
colors = {"base": "#7a9cc6", "post": "#9a9a9a", "block": "#d4a35f"}
fig = plt.figure(figsize=(14, 6))
views = [(20, -55, "3D view"), (0, -90, "Side view"), (0, 0, "Front view")]
for k, (elev, azim, title) in enumerate(views):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    for name, dimtags in parts.items():
        tris = []
        for _, face in gmsh.model.getBoundary(dimtags, oriented=False):
            types, _, conn = gmsh.model.mesh.getElements(2, face)
            if len(types) == 0:
                continue
            tags, xyz, _ = gmsh.model.mesh.getNodes(2, face, includeBoundary=True)
            where = {t: i for i, t in enumerate(tags)}
            pts = xyz.reshape(-1, 3) * 1000
            tris += [pts[[where[n] for n in tri]] for tri in conn[0].reshape(-1, 3)]
        ax.add_collection3d(Poly3DCollection(tris, facecolor=colors[name], edgecolor="k", linewidth=0.05))
    ax.set_xlim(-55, 55); ax.set_ylim(-55, 55); ax.set_zlim(-10, 120)
    ax.set_box_aspect((110, 110, 130))
    ax.view_init(elev, azim); ax.set_title(title)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)"); ax.set_zlabel("z = up (mm)")
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in colors.values()],
           labels=["BA2 base", "post", "block (stand-in for the mount)"], loc="lower center", ncol=3)
plt.savefig("stack_block.png", dpi=120)
print("Saved stack_block.png")
gmsh.finalize()