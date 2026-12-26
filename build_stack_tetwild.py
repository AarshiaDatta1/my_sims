"""Mesh the REAL stack (BA2 base + post + the full 30-piece Polaris-K1 mount) with TetWild.

gmsh can't mesh the inside of the real Polaris file, because its pieces overlap.
So instead:
  1. gmsh covers the outside SURFACE of every piece with triangles (this works).
  2. TetWild fills that whole shape with tetrahedra. It is fine with overlapping pieces.
  3. Each tetrahedron is labeled base / post / mount by its height.
Saves cad/stack_tetwild.msh for fawkes_stack_tetwild.py. Takes a few minutes.
"""
import math
import time
import numpy as np
import gmsh
import pytetwild

MM = 1e-3
INCH = 25.4 * MM
POST_D = 0.75 * INCH
POST_L = 2.625 * INCH

EDGE = 5.0          # mm, target tetrahedron size (smaller = more accurate but slower)

# ---- 1. Place the three parts (same positions as build_stack.py) ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCScaling", MM)
occ = gmsh.model.occ

base = occ.importShapes("cad/BA2-Step.step")
occ.translate(base, 49.06 * MM, -12.05084 * MM, -0.57 * MM)
occ.rotate(base, 0, 0, 0, 1, 0, 0, math.pi / 2)
post = [(3, occ.addCylinder(0, 0, 0, 0, 0, POST_L, POST_D / 2))]
mount = occ.importShapes("cad/POLARIS-K1-Step.step")
occ.translate(mount, -24.765 * MM, -0.635 * MM, -2.959 * MM)
occ.rotate(mount, 0, 0, 0, 0, 1, 0, math.pi / 2)
occ.translate(mount, 0, 0, POST_L)
occ.synchronize()
print(f"Pieces: base {len(base)}, post {len(post)}, mount {len(mount)}")

# ---- 2. Cover the outside surface of every piece with triangles ----
gmsh.option.setNumber("Mesh.MeshSizeMax", 2 * MM)
gmsh.option.setNumber("Mesh.MeshSizeMin", 0.2 * MM)
gmsh.model.mesh.generate(2)

node_tags, xyz, _ = gmsh.model.mesh.getNodes()
points = xyz.reshape(-1, 3) / MM                     # in mm (TetWild works better with numbers near 1)
index = {t: i for i, t in enumerate(node_tags)}
triangles = []
for dim, surf in gmsh.model.getEntities(2):
    types, _, conn = gmsh.model.mesh.getElements(2, surf)
    for typ, c in zip(types, conn):
        if typ == 2:                                  # type 2 = triangle
            triangles.append(c.reshape(-1, 3))
triangles = np.vectorize(index.get)(np.vstack(triangles)).astype(np.int32)
gmsh.finalize()
print(f"Surface: {len(points)} points, {len(triangles)} triangles")

# ---- 3. TetWild: fill the shape with tetrahedra ----
print("Running TetWild (a few minutes)...")
t0 = time.time()
verts, tets = pytetwild.tetrahedralize(points, triangles, edge_length_abs=EDGE,
                                       coarsen=True, quiet=True)
print(f"TetWild done in {time.time() - t0:.0f} s: {len(verts)} points, {len(tets)} tetrahedra")

# ---- 4. Label each tetrahedron by its height: base / post / mount ----
corners = verts[tets]                                 # mm
z_center = corners.mean(axis=1)[:, 2]
part = np.where(z_center < 0, 1, np.where(z_center <= POST_L / MM, 2, 3))   # 1 = base, 2 = post, 3 = mount
vol = np.abs(np.einsum("ij,ij->i",
                       np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]),
                       corners[:, 3] - corners[:, 0])) / 6           # mm^3
for tag, name, rho in [(1, "base", 2700), (2, "post", 8000), (3, "mount", 8000)]:
    v = vol[part == tag].sum()
    print(f"  {name:5s}: {v:8.0f} mm^3  ->  {v * 1e-9 * rho * 1000:5.0f} g")

# ---- 5. Save as a gmsh mesh file (in meters) with the three labels ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("stack_tetwild")
for tag in (1, 2, 3):
    gmsh.model.addDiscreteEntity(3, tag)
gmsh.model.mesh.addNodes(3, 1, np.arange(1, len(verts) + 1), (verts * MM).ravel())
next_tag = 1
for tag, name in [(1, "base"), (2, "post"), (3, "mount")]:
    mine = tets[part == tag] + 1
    gmsh.model.mesh.addElementsByType(tag, 4, np.arange(next_tag, next_tag + len(mine)), mine.ravel())
    next_tag += len(mine)
    gmsh.model.addPhysicalGroup(3, [tag], tag, name=name)
gmsh.write("cad/stack_tetwild.msh")
gmsh.finalize()
print("Saved cad/stack_tetwild.msh")

# ---- 6. Picture of the new mesh (outside faces, colored by part) ----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

faces = np.vstack([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]])
owner = np.tile(part, 4)
key = np.sort(faces, axis=1)
_, first, count = np.unique(key, axis=0, return_index=True, return_counts=True)
outside = first[count == 1]                           # faces used by only one tetrahedron = the outside
colors = {1: "#7a9cc6", 2: "#9a9a9a", 3: "#d9a860"}

fig = plt.figure(figsize=(15, 5.5))
for k, (elev, azim, title) in enumerate([(20, -55, "3D view"), (0, -90, "Side view"), (0, 0, "Front view")]):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    for tag in (1, 2, 3):
        f = outside[owner[outside] == tag]
        ax.add_collection3d(Poly3DCollection(verts[faces[f]], facecolor=colors[tag],
                                             edgecolor="k", linewidth=0.05))
    ax.set_xlim(-60, 60); ax.set_ylim(-60, 60); ax.set_zlim(-10, 120)
    ax.set_box_aspect((120, 120, 130))
    ax.view_init(elev, azim)
    ax.set_title(title)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)"); ax.set_zlabel("z (mm)")
fig.suptitle("TetWild mesh of the real stack (blue = base, gray = post, orange = Polaris mount)")
plt.tight_layout()
plt.savefig("stack_tetwild.png", dpi=110)
print("Saved stack_tetwild.png")