"""fawkes FEA of the GOOD setup: BA2 base (aluminum) + post (steel) + block standing in for the mount (steel).
Uses Rana's multi-material eigenmode solver."""
import math
import numpy as np
import gmsh
from mpi4py import MPI
try:
    from dolfinx.io import gmsh as gmshio      # newer dolfinx
except ImportError:
    from dolfinx.io import gmshio              # older dolfinx

from fawkes.materials import Material, AL6061_T6
from fawkes.eigenmodes_multimaterial import compute_eigenmodes_multimaterial

MM = 1e-3
INCH = 25.4 * MM
POST_D = 0.75 * INCH
POST_L = 2.625 * INCH

# Stainless steel 304. Only E, nu, rho matter for resonances; the rest are required by fawkes but unused here.
SS304 = Material(name="SS304", E=193e9, nu=0.29, rho=8000,
                 cp=500, k_th=16.2, alpha_T=17.3e-6, phi=1e-4, n_opt=1.0, dn_dT=0.0)

# ---- Block (numbers from measure_mount.py) ----
MOUNT_VOL = 27972 * MM**3
COM_X, COM_Y, COM_Z = 0.27 * MM, -6.33 * MM, 85.71 * MM
BLOCK_W = 2 * INCH
BLOCK_H = 2 * (COM_Z - POST_L)
BLOCK_T = MOUNT_VOL / (BLOCK_W * BLOCK_H)


# ---- 1. Build the stack (same as build_stack_block.py) ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCScaling", MM)
occ = gmsh.model.occ

base = occ.importShapes("cad/BA2-Step.step")
occ.translate(base, 49.06 * MM, -12.05084 * MM, -0.57 * MM)
occ.rotate(base, 0, 0, 0, 1, 0, 0, math.pi / 2)
post = [(3, occ.addCylinder(0, 0, 0, 0, 0, POST_L, POST_D / 2))]
block = [(3, occ.addBox(COM_X - BLOCK_T / 2, COM_Y - BLOCK_W / 2, POST_L, BLOCK_T, BLOCK_W, BLOCK_H))]

occ.synchronize()
out, out_map = occ.fragment(base + post, block)
occ.synchronize()
gmsh.model.addPhysicalGroup(3, [t for d, t in out_map[0]], 1, name="base")
gmsh.model.addPhysicalGroup(3, [t for d, t in out_map[1]], 2, name="post")
gmsh.model.addPhysicalGroup(3, [t for d, t in out_map[2]], 3, name="block")

# ---- 2. Chop into pieces and hand to dolfinx ----
gmsh.option.setNumber("Mesh.MeshSizeMax", 3 * MM)
gmsh.model.mesh.generate(3)
res = gmshio.model_to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=3)
if isinstance(res, tuple):
    domain, cell_tags = res[0], res[1]
else:
    domain, cell_tags = res.mesh, res.cell_tags
gmsh.finalize()

# ---- 3. Adhikari's multi-material solver: base = aluminum, post + block = steel, bottom of base clamped ----
z_bottom = domain.geometry.x[:, 2].min()
freqs, modes = compute_eigenmodes_multimaterial(
    domain, cell_tags,
    materials_per_tag={1: AL6061_T6, 2: SS304, 3: SS304},
    n_eigs=8, degree=2,
    clamp_locators=[lambda x: np.isclose(x[2], z_bottom, atol=1e-6)],
)

# ---- 4. Label each mode by how the block (the mount) moves ----
def kind_of(mode):
    u = mode.x.array.reshape(-1, 3)
    X = mode.function_space.tabulate_dof_coordinates()
    top = X[:, 2] > POST_L                     # points in the block
    u, X = u[top], X[top]
    ux, uy, uz = u[:, 0], u[:, 1], u[:, 2]
    x, y = X[:, 0], X[:, 1]
    total = (u**2).sum()
    swirl = abs((-y*ux + x*uy).sum()) / math.sqrt(((ux**2 + uy**2).sum()) * ((x**2 + y**2).sum()))
    if swirl > 0.5:
        return "twist (turns around the post)"
    if (uz**2).sum() / total > 0.6:
        return "up-down"
    if (ux**2).sum() > (uy**2).sum():
        return "sway front-back (along the laser beam)"
    return "sway side-to-side"

print("\nResonant frequencies of the stack:")
for i, (f, m) in enumerate(zip(freqs, modes), start=1):
    print(f"  Mode {i}: {f:8.1f} Hz   {kind_of(m)}")




    #GRAPHS



    # ---- 5. Graphs ----
# import matplotlib
# matplotlib.use("Agg")
# import matplotlib.pyplot as plt

# labels = [kind_of(m) for m in modes]

# # Graph 1: bar chart of the resonant frequencies
# fig, ax = plt.subplots(figsize=(9, 5))
# names = [f"Mode {i}" for i in range(1, len(freqs) + 1)]
# ax.barh(names[::-1], list(freqs)[::-1], color="#4a7ab8")
# for i, (f, k) in enumerate(zip(list(freqs)[::-1], labels[::-1])):
#     ax.text(f, i, f"  {f:.0f} Hz  ({k})", va="center", fontsize=9)
# ax.set_xscale("log")
# ax.set_xlabel("Frequency (Hz)")
# ax.set_title("Resonant frequencies of the stack (BA2 + post + 224 g block)")
# ax.set_xlim(min(freqs) * 0.7, max(freqs) * 20)
# plt.tight_layout()
# plt.savefig("graph_frequencies.png", dpi=130)
# print("Saved graph_frequencies.png")

# # Graph 2: shapes of the first 4 modes (gray = still, colored = moving, exaggerated)
# X = modes[0].function_space.tabulate_dof_coordinates() * 1000      # points, in mm
# n_show = min(4, len(modes))
# fig = plt.figure(figsize=(4.2 * n_show, 9))
# for j in range(n_show):
#     u = modes[j].x.array.reshape(-1, 3)
#     u = u / np.abs(u).max() * 12                                       # biggest motion drawn as 12 mm
#     moved = X + u
#     size = np.linalg.norm(u, axis=1)
#     for row, (elev, azim, view) in enumerate([(0, -90, "side view"), (0, 0, "front view")]):
#         ax = fig.add_subplot(2, n_show, row * n_show + j + 1, projection="3d")
#         ax.scatter(X[::5, 0], X[::5, 1], X[::5, 2], s=0.3, color="0.8")
#         ax.scatter(moved[::5, 0], moved[::5, 1], moved[::5, 2], s=0.6, c=size[::5], cmap="viridis")
#         ax.set_xlim(-60, 60); ax.set_ylim(-60, 60); ax.set_zlim(-10, 130)
#         ax.set_box_aspect((120, 120, 140))
#         ax.view_init(elev, azim)
#         ax.set_title(f"Mode {j+1}: {freqs[j]:.0f} Hz ({view})\n{labels[j]}", fontsize=9)
#         ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)"); ax.set_zlabel("z (mm)")
# fig.suptitle("Mode shapes (gray = at rest, colored = moving; motion exaggerated, yellow = moves most)")
# plt.tight_layout()
# plt.savefig("graph_mode_shapes.png", dpi=110)
# print("Saved graph_mode_shapes.png")




# # ---- 6. Frequency response (side-to-side): how much the mirror moves when the table shakes ----
# import ufl
# from dolfinx import fem

# Q = 100                                   # damping guess: sets peak HEIGHTS, not where they are
# rho = fem.Function(fem.functionspace(domain, ("DG", 0)))      # density of each tiny piece
# for tag, mat in {1: AL6061_T6, 2: SS304, 3: SS304}.items():
#     rho.x.array[cell_tags.find(tag)] = mat.rho

# f = np.logspace(1, np.log10(20000), 4000)  # 10 Hz to 20 kHz
# w = 2 * np.pi * f
# Xdof = modes[0].function_space.tabulate_dof_coordinates()
# top = Xdof[:, 2] > POST_L                  # points in the block (the mirror mount)

# fig, ax = plt.subplots(figsize=(9, 5.5))
# for comp, name in [(1, "table shakes side-to-side (y)")]:
#     e = ufl.as_vector([1.0 if i == comp else 0.0 for i in range(3)])
#     total = np.zeros_like(w, dtype=complex)
#     for fn, phi in zip(freqs, modes):
#         wn = 2 * np.pi * fn
#         gamma = fem.assemble_scalar(fem.form(rho * ufl.dot(phi, e) * ufl.dx)) / \
#                 fem.assemble_scalar(fem.form(rho * ufl.dot(phi, phi) * ufl.dx))   # how hard shaking pushes this mode
#         phi_top = phi.x.array.reshape(-1, 3)[top, comp].mean()                      # how much the mount moves in it
#         total += gamma * phi_top / (wn**2 - w**2 + 1j * w * wn / Q)
#     T = np.abs(1 + w**2 * total)            # mirror motion / table motion
#     ax.loglog(f, T, label=name)
# for fn in freqs:
#     ax.axvline(fn, color="0.85", linewidth=0.8, zorder=0)
# ax.set_xlabel("Frequency (Hz)")
# ax.set_ylabel("Mirror motion / table motion")
# ax.set_title(f"Simulated frequency response, side-to-side (Q = {Q}, 224 g block)")
# ax.legend()
# ax.grid(True, which="both", alpha=0.3)
# plt.tight_layout()
# plt.savefig("graph_frequency_response.png", dpi=130)
# print("Saved graph_frequency_response.png")




# ---- 5. Graphs of modes for table shaking ----

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

labels = [kind_of(m) for m in modes]

# Graph 1: bar chart of the resonant frequencies
fig, ax = plt.subplots(figsize=(9, 5))
names = [f"Mode {i}" for i in range(1, len(freqs) + 1)]
ax.barh(names[::-1], list(freqs)[::-1], color="#4a7ab8")
for i, (f, k) in enumerate(zip(list(freqs)[::-1], labels[::-1])):
    ax.text(f, i, f"  {f:.0f} Hz  ({k})", va="center", fontsize=9)
ax.set_xscale("log")
ax.set_xlabel("Frequency (Hz)")
ax.set_title("Resonant frequencies of the stack (BA2 + post + 224 g block)")
ax.set_xlim(min(freqs) * 0.7, max(freqs) * 20)
plt.tight_layout()
plt.savefig("graph_frequencies.png", dpi=130)
print("Saved graph_frequencies.png")

# Graph 2: shapes of the first 4 modes (gray = still, colored = moving, exaggerated)
X = modes[0].function_space.tabulate_dof_coordinates() * 1000      # points, in mm
n_show = min(4, len(modes))
fig = plt.figure(figsize=(4.2 * n_show, 9))
for j in range(n_show):
    u = modes[j].x.array.reshape(-1, 3)
    u = u / np.abs(u).max() * 12                                       # biggest motion drawn as 12 mm
    moved = X + u
    size = np.linalg.norm(u, axis=1)
    for row, (elev, azim, view) in enumerate([(0, -90, "side view"), (0, 0, "front view")]):
        ax = fig.add_subplot(2, n_show, row * n_show + j + 1, projection="3d")
        ax.scatter(X[::5, 0], X[::5, 1], X[::5, 2], s=0.3, color="0.8")
        ax.scatter(moved[::5, 0], moved[::5, 1], moved[::5, 2], s=0.6, c=size[::5], cmap="viridis")
        ax.set_xlim(-60, 60); ax.set_ylim(-60, 60); ax.set_zlim(-10, 130)
        ax.set_box_aspect((120, 120, 140))
        ax.view_init(elev, azim)
        ax.set_title(f"Mode {j+1}: {freqs[j]:.0f} Hz ({view})\n{labels[j]}", fontsize=9)
        ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)"); ax.set_zlabel("z (mm)")
fig.suptitle("Mode shapes (gray = at rest, colored = moving; motion exaggerated, yellow = moves most)")
plt.tight_layout()
plt.savefig("graph_mode_shapes.png", dpi=110)
print("Saved graph_mode_shapes.png")




# ---- 6. Frequency response (side-to-side): how much the mirror moves when the table shakes ----
import ufl
from dolfinx import fem

Q = 100                                   # damping guess: sets peak HEIGHTS, not where they are
rho = fem.Function(fem.functionspace(domain, ("DG", 0)))      # density of each tiny piece
for tag, mat in {1: AL6061_T6, 2: SS304, 3: SS304}.items():
    rho.x.array[cell_tags.find(tag)] = mat.rho

f = np.logspace(1, np.log10(20000), 4000)  # 10 Hz to 20 kHz
w = 2 * np.pi * f
Xdof = modes[0].function_space.tabulate_dof_coordinates()
top = Xdof[:, 2] > POST_L                  # points in the block (the mirror mount)

fig, ax = plt.subplots(figsize=(9, 5.5))
for comp, name in [(1, "table shakes side-to-side (y)")]:
    e = ufl.as_vector([1.0 if i == comp else 0.0 for i in range(3)])
    total = np.zeros_like(w, dtype=complex)
    for fn, phi in zip(freqs[:1], modes[:1]):     # only Mode 1
        wn = 2 * np.pi * fn
        gamma = fem.assemble_scalar(fem.form(rho * ufl.dot(phi, e) * ufl.dx)) / \
                fem.assemble_scalar(fem.form(rho * ufl.dot(phi, phi) * ufl.dx))   # how hard shaking pushes this mode
        phi_top = phi.x.array.reshape(-1, 3)[top, comp].mean()                      # how much the mount moves in it
        total += gamma * phi_top / (wn**2 - w**2 + 1j * w * wn / Q)
    T = np.abs(1 + w**2 * total)            # mirror motion / table motion
    ax.loglog(f, T, label=name)
for fn in freqs[:1]:
    ax.axvline(fn, color="0.85", linewidth=0.8, zorder=0)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Mirror motion / table motion")
ax.set_title(f"Simulated frequency response, side-to-side (Q = {Q}, 224 g block)")
ax.legend()
ax.grid(True, which="both", alpha=0.3)


#_________________________________________
TABLE_MOTION = 0.1e-9                      # m, assumed table shaking (0.1 nm, quiet lab)
ax2 = ax.twinx()                           # second y-axis on the right
ax2.set_yscale("log")
lo, hi = ax.get_ylim()
ax2.set_ylim(lo * TABLE_MOTION * 1e9, hi * TABLE_MOTION * 1e9)
ax2.set_ylabel(f"Mirror motion (nm) if table shakes {TABLE_MOTION*1e9:g} nm")

plt.tight_layout()
plt.savefig("graph_frequency_response_tableshaking.png", dpi=130)

print("Saved graph_frequency_response_tableshaking.png")



# ---- 7. Frequency response for a TAP on the mount (side-to-side) ----
J = 0.002          # N*s, size of the tap (force x contact time), guessed light tap
comp = 1           # 1 = y = side-to-side

H = np.zeros_like(w, dtype=complex)        # mirror motion per newton of force
for fn, phi in zip(freqs, modes):
    wn = 2 * np.pi * fn
    m_n = fem.assemble_scalar(fem.form(rho * ufl.dot(phi, phi) * ufl.dx))   # how much mass moves in this mode
    phi_top = phi.x.array.reshape(-1, 3)[top, comp].mean()                    # how much the mount moves in this mode
    H += phi_top**2 / (m_n * (wn**2 - w**2 + 1j * w * wn / Q))

# Signal strength for one tap (Mode 1, 515 Hz)
phi1 = modes[0].x.array.reshape(-1, 3)[top, comp].mean()
m1 = fem.assemble_scalar(fem.form(rho * ufl.dot(modes[0], modes[0]) * ufl.dx))
M_eff = m1 / phi1**2                       # how heavy the stack "acts" when it sways
v0 = J / M_eff                             # mirror speed right after the tap (what the vibrometer reads)
x0 = v0 / (2 * np.pi * freqs[0])           # how far the mirror moves
print(f"\nTap test ({freqs[0]:.1f} Hz):")
print(f"  Effective mass: {M_eff*1000:.0f} g")
print(f"  Mirror speed:   {v0*1000:.2f} mm/s")
print(f"  Mirror motion:  {x0*1e6:.2f} um")

fig, ax = plt.subplots(figsize=(9, 5.5))
ax.loglog(f, np.abs(H), label="tap on the mount, side-to-side (y)")
for fn in freqs:
    ax.axvline(fn, color="0.85", linewidth=0.8, zorder=0)
i_peak = np.argmax(np.abs(H))
ax.annotate(f"{f[i_peak]:.0f} Hz\nafter a {J} N*s tap:\nmirror moves {x0*1e6:.2f} um ({v0*1000:.1f} mm/s)",
            xy=(f[i_peak], np.abs(H)[i_peak]), xytext=(f[i_peak] * 2, np.abs(H)[i_peak] / 5),
            arrowprops=dict(arrowstyle="->"))
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Mirror motion per newton of force (m per N)")
ax.set_title(f"Simulated frequency response for a tap on the mount (Q = {Q})")
ax.legend()
ax.grid(True, which="both", alpha=0.3)
plt.tight_layout()
plt.savefig("graph_tap_response.png", dpi=130)
print("Saved graph_tap_response.png")

# ---- 8. Frequency response AND expected signal strength for a tap, on one graph ----
T_REC = 1.0            # s, how long the spectrum analyzer records after the tap

response = np.abs(H)                                 # frequency response: mirror motion per newton (m/N)
signal = np.sqrt(2 / T_REC) * w * np.abs(H) * J      # expected signal after the tap, (m/s)/sqrt(Hz)

fig, ax = plt.subplots(figsize=(9, 5.5))

# Line 1 (left axis): frequency response
line1, = ax.loglog(f, response, color="#4a7ab8", label="frequency response (left axis)")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Mirror motion per newton (m/N)", color="#4a7ab8")

# Line 2 (right axis): expected signal strength
ax2 = ax.twinx()
line2, = ax2.loglog(f, signal, color="#e08a2c", linestyle="--",
                    label=f"expected signal after a {J} N*s tap (right axis)")
ax2.set_ylabel("Expected signal ((m/s)/sqrt(Hz))", color="#e08a2c")

# Label the peak
i_peak = np.argmax(signal)
ax2.annotate(f"{f[i_peak]:.0f} Hz\nexpected signal: {signal[i_peak]:.1e} (m/s)/sqrt(Hz)",
             xy=(f[i_peak], signal[i_peak]), xytext=(f[i_peak] / 8, signal[i_peak] / 3),
             arrowprops=dict(arrowstyle="->"))


# Noise floor estimates (right axis, same units as the expected signal)
LAMBDA = 633e-9          # m, laser wavelength (assumed HeNe)
P_RETURN = 100e-6        # W, light coming back into the vibrometer (assumed)
hnu = 6.626e-34 * 3e8 / LAMBDA                                  # energy of one photon (J)
dx_shot = LAMBDA / (4 * np.pi) * np.sqrt(2 * hnu / P_RETURN)    # shot-noise motion limit, m/sqrt(Hz)
noise_shot = w * dx_shot                                        # as speed: (m/s)/sqrt(Hz)

line3, = ax2.loglog(f, noise_shot, color="#5cb85c", linestyle=":", label="physics limit (shot noise)")



ax.set_xticks([10, 100, 515, 1000, 10000])
ax.set_xticklabels(["10", "100", "515", "1000", "10000"])
#ax.legend(handles=[line1, line2], loc="lower left")
ax.legend(handles=[line1, line2, line3], loc="lower left")
ax.grid(True, which="both", alpha=0.3)
ax.set_title(f"Frequency response and expected signal for a tap (Q = {Q})")
plt.tight_layout()
plt.savefig("graph_tap_signal.png", dpi=130)
print(f"Peak: {f[i_peak]:.1f} Hz, expected signal {signal[i_peak]:.2e} (m/s)/sqrt(Hz)")
print("Saved graph_tap_signal.png")







# # ---- 7. Table shaking: how much the mirror actually moves ----
# TABLE_MOTION = 0.1e-9            # m, how much the table shakes side-to-side (guess: 1 nm)

# mirror_motion = T * TABLE_MOTION          # m, mirror motion at each frequency

# i_peak = np.argmax(mirror_motion)         # where the biggest motion is
# print(f"\nTable shakes {TABLE_MOTION*1e9:.1f} nm side-to-side:")
# print(f"  Resonance at {f[i_peak]:.1f} Hz")
# print(f"  Mirror moves {mirror_motion[i_peak]*1e9:.1f} nm there")
# print(f"  Mirror speed there: {mirror_motion[i_peak]*w[i_peak]*1000:.4f} mm/s")

# fig, ax = plt.subplots(figsize=(9, 5.5))
# ax.loglog(f, mirror_motion * 1e9, label=f"table shakes {TABLE_MOTION*1e9:.0f} nm side-to-side")
# ax.axvline(f[i_peak], color="0.85", linewidth=0.8, zorder=0)
# ax.set_xlabel("Frequency (Hz)")
# ax.set_ylabel("Mirror motion (nm)")
# ax.set_title(f"Mirror motion when the table shakes (Q = {Q})")
# ax.legend()
# ax.grid(True, which="both", alpha=0.3)
# plt.tight_layout()
# plt.savefig("graph_table_shake_motion.png", dpi=130)
# print("Saved graph_table_shake_motion.png")