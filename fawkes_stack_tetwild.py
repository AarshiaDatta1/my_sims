"""fawkes FEA of the REAL stack: BA2 base (aluminum) + post (steel) + full Polaris-K1 mount (steel).
Uses the TetWild mesh from build_stack_tetwild.py (run that first). Same solver as fawkes_stack.py."""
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
POST_L = 2.625 * INCH

SS304 = Material(name="SS304", E=193e9, nu=0.29, rho=8000,
                 cp=500, k_th=16.2, alpha_T=17.3e-6, phi=1e-4, n_opt=1.0, dn_dT=0.0)

# ---- 1. Load the TetWild mesh (labels: 1 = base, 2 = post, 3 = mount) ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.open("cad/stack_tetwild.msh")
res = gmshio.model_to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=3)
if isinstance(res, tuple):
    domain, cell_tags = res[0], res[1]
else:
    domain, cell_tags = res.mesh, res.cell_tags
gmsh.finalize()

# ---- 2. Same solver: base = aluminum, post + mount = steel, bottom of base clamped ----
# TetWild can shift the surface by a hair, so "the bottom" = anything within 0.3 mm of the lowest point.
z_bottom = domain.geometry.x[:, 2].min()
freqs, modes = compute_eigenmodes_multimaterial(
    domain, cell_tags,
    materials_per_tag={1: AL6061_T6, 2: SS304, 3: SS304},
    n_eigs=8, degree=2,
    clamp_locators=[lambda x: x[2] < z_bottom + 0.3 * MM],
)

# ---- 3. Label each mode by how the mount moves (same as fawkes_stack.py) ----
def kind_of(mode):
    u = mode.x.array.reshape(-1, 3)
    X = mode.function_space.tabulate_dof_coordinates()
    top = X[:, 2] > POST_L                     # points in the mount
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

labels = [kind_of(m) for m in modes]
BLOCK = [515.3, 582.9, 2263.8, 3716.4, 4709.6, 5891.6, 11746.2, 11935.4]   # from fawkes_stack.py (block mount)

print("\nResonant frequencies of the REAL stack (TetWild mesh):")
print("  Mode   real mount    block mount   motion")
for i, (f, k) in enumerate(zip(freqs, labels), start=1):
    b = f"{BLOCK[i-1]:8.1f} Hz" if i <= len(BLOCK) else "        -"
    print(f"  {i:4d}   {f:8.1f} Hz   {b}   {k}")

# ---- 4. Bar chart ----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(9, 5))
names = [f"Mode {i}" for i in range(1, len(freqs) + 1)]
ax.barh(names[::-1], list(freqs)[::-1], color="#d9a860")
for i, (f, k) in enumerate(zip(list(freqs)[::-1], labels[::-1])):
    ax.text(f, i, f"  {f:.0f} Hz  ({k})", va="center", fontsize=9)
ax.set_xscale("log")
ax.set_xlabel("Frequency (Hz)")
ax.set_title("Resonant frequencies of the stack (BA2 + post + REAL Polaris mount, TetWild mesh)")
ax.set_xlim(min(freqs) * 0.7, max(freqs) * 20)
plt.tight_layout()
plt.savefig("graph_frequencies_tetwild.png", dpi=130)
print("Saved graph_frequencies_tetwild.png")


# ---- 5. Frequency response (side-to-side, Mode 1): how much the mirror moves when the table shakes ----
import ufl
from dolfinx import fem

Q = 100                                   # damping guess: sets peak HEIGHTS, not where they are
rho = fem.Function(fem.functionspace(domain, ("DG", 0)))      # density of each tiny piece
for tag, mat in {1: AL6061_T6, 2: SS304, 3: SS304}.items():
    rho.x.array[cell_tags.find(tag)] = mat.rho

f = np.logspace(1, np.log10(20000), 4000)  # 10 Hz to 20 kHz
w = 2 * np.pi * f
Xdof = modes[0].function_space.tabulate_dof_coordinates()
top = Xdof[:, 2] > POST_L                  # points in the mount

comp = 1                                   # 1 = y = side-to-side
e = ufl.as_vector([1.0 if i == comp else 0.0 for i in range(3)])
total = np.zeros_like(w, dtype=complex)
for fn, phi in zip(freqs[:1], modes[:1]):  # only Mode 1
    wn = 2 * np.pi * fn
    gamma = fem.assemble_scalar(fem.form(rho * ufl.dot(phi, e) * ufl.dx)) / \
            fem.assemble_scalar(fem.form(rho * ufl.dot(phi, phi) * ufl.dx))   # how hard shaking pushes this mode
    phi_top = phi.x.array.reshape(-1, 3)[top, comp].mean()                      # how much the mount moves in it
    total += gamma * phi_top / (wn**2 - w**2 + 1j * w * wn / Q)
T = np.abs(1 + w**2 * total)               # mirror motion / table motion

fig, ax = plt.subplots(figsize=(9, 5.5))
ax.loglog(f, T, label="table shakes side-to-side (y)")
ax.axvline(freqs[0], color="0.85", linewidth=0.8, zorder=0)
i_peak = np.argmax(T)
ax.annotate(f"{f[i_peak]:.0f} Hz", xy=(f[i_peak], T[i_peak]), xytext=(f[i_peak] * 2, T[i_peak] / 3),
            arrowprops=dict(arrowstyle="->"))
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Mirror motion / table motion")
ax.set_title(f"Simulated frequency response, side-to-side, REAL Polaris mount (Q = {Q})")
ax.legend()
ax.grid(True, which="both", alpha=0.3)
plt.tight_layout()
plt.savefig("graph_frequency_response_tetwild.png", dpi=130)
print(f"Peak at {f[i_peak]:.1f} Hz")
print("Saved graph_frequency_response_tetwild.png")